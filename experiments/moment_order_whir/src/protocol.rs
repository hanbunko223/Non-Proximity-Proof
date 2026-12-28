use super::*;
use bincode::Options;
use database::*;
use gates::{Cubic, Quad};
use linear::{Claims, Linear};
use moment::*;
use p3_whir::fiat_shamir::domain_separator::DomainSeparator;
use seed::Kind;
use std::io::BufRead;
use std::process::{Child, Command, Stdio};
const FRAME: usize = (match LGK {
    15 => 576,
    16 => 624,
    17 => 672,
    _ => unreachable!(),
}) * 1024;
#[derive(Serialize, Deserialize)]
struct Proof {
    root: D,
    lookup_root: D,
    cap: Cap,
    answers: Answers,
    seed: seed::Sample,
    post: seed::Sample,
    auth: artemis::Proof,
    gates: [gates::Transcript; 2],
    #[cfg(feature = "compact")]
    product: gates::Transcript,
    opening: Opening,
}
fn transcript(raw: &[u8], vk: [D; 2], params: &Cfg, root: D) -> Ch {
    let mut initial = b"moment-order-v1/lookup/two-rs/6x26/".to_vec();
    initial.extend((DIM as u32).to_le_bytes());
    initial.extend(PROFILE.as_bytes());
    initial.extend(vk[0]);
    initial.extend(vk[1]);
    initial.extend(raw);
    let mut ch = Ch::from_hasher(initial, Sha);
    let mut ds = DomainSeparator::<E, F>::new(vec![]);
    ds.add_zk_whir_relation_proof::<Ch, 32>(params, &[]);
    ds.observe_domain_separator(&mut ch);
    bind_bytes(&mut ch, 104, &root);
    ch
}
fn frame(raw: &[u8], proof: &Proof) -> Vec<u8> {
    let mut packet = raw.to_vec();
    bincode::serialize_into(&mut packet, proof).unwrap();
    assert!(packet.len() <= PUB + FRAME, "{} bytes", packet.len());
    packet.resize(PUB + FRAME, 0);
    packet
}
fn parse(packet: &[u8]) -> (&[u8], Proof) {
    assert_eq!(packet.len(), PUB + FRAME);
    let raw = &packet[..PUB];
    let proof = bincode::DefaultOptions::new()
        .with_fixint_encoding()
        .with_limit(FRAME as u64)
        .allow_trailing_bytes()
        .deserialize::<Proof>(&packet[PUB..])
        .unwrap();
    assert!(frame(raw, &proof) == packet);
    assert_eq!(proof.cap.num_roots(), 1);
    let whir = &proof.opening;
    for cap in whir
        .sumcheck_mask_commitments
        .iter()
        .chain(
            whir.rounds
                .iter()
                .flat_map(|t| [&t.commitment, &t.mask_commitment]),
        )
        .chain([&whir.base_case.fresh_main_commitment])
        .chain(&whir.base_case.fresh_mask_commitments)
    {
        assert_eq!(cap.num_roots(), 1);
    }
    assert_eq!(whir.base_case.pow_witness, F::ZERO);
    (raw, proof)
}
fn verify(key: &artemis::Key, packet: &[u8], dense: bool) {
    let (raw, p) = parse(packet);
    let s = validate(raw, key.roots[0], &p.answers);
    let params = cfg(LOG);
    let mt = M::new(Sha, Sha, 0);
    let mut ch = transcript(raw, key.roots, &params, p.root);
    let cubic = Cubic::draw(&mut ch);
    let cp = gates::replay(&mut ch, &p.gates[0], true);
    bind_bytes(&mut ch, 105, &p.lookup_root);
    let lookup = Lookup::draw(&mut ch);
    let table = Table::new(&cp.path);
    let projection = artemis::Projection::new(&cp.path);
    ch.observe(p.cap.clone());
    let early = [
        seed::verify(&mut ch, p.root, &p.seed, Kind::Interval),
        seed::verify(&mut ch, p.lookup_root, &p.post, Kind::Lookup),
    ];
    let auth = artemis::verify(&mut ch, key, &s, &p.auth, &projection);
    let quad = Quad::draw(&mut ch);
    let qp = gates::replay(&mut ch, &p.gates[1], false);
    #[cfg(feature = "compact")]
    let check = packed::Check::draw(&mut ch);
    #[cfg(feature = "compact")]
    let trace = packed::replay(&mut ch, &p.product);
    let c = Claims {
        #[cfg(feature = "compact")]
        product: (&check, &p.product, &trace),
        h: s.h,
        cubic: &cubic,
        quad: &quad,
        lookup: &lookup,
        table: &table,
        gates: &p.gates,
        paths: &[cp, qp],
        early: &early,
    };
    let bound = Linear::new(&mut ch, c, auth.ipa.unwrap().dense()).verifier(dense);
    HidingWhirVerifier::new(&params, &mt)
        .verify_relation(&p.opening, &p.cap, bound, vec![], &mut ch)
        .unwrap();
}
fn read_fixed(path: &str, n: usize) -> Vec<u8> {
    let f = fs::File::open(path).unwrap();
    assert_eq!(f.metadata().unwrap().len(), n as u64);
    let mut buf = vec![];
    f.take(n as u64 + 1).read_to_end(&mut buf).unwrap();
    assert_eq!(buf.len(), n);
    buf
}
pub fn check(a: &[String]) {
    let key = artemis::Key::read(Path::new(&a[2]), None);
    let packet = read_fixed(&a[3], PUB + FRAME);
    if a[1] == "verify-expected" {
        assert_eq!(a.len(), 5);
        // The caller supplies the exact expected public tuple. Read the
        // response once so the bytes checked are the bytes verified.
        assert_eq!(read_fixed(&a[4], PUB), packet[..PUB]);
        verify(&key, &packet, false);
    } else {
        assert!(a.len() == 4 || (a.len() == 5 && a[4] == "dense"));
        verify(&key, &packet, a.len() == 5);
    }
}
pub fn resident(a: &[String]) {
    let t = Instant::now();
    let key = artemis::Key::read(Path::new(&a[2]), None);
    println!(
        "{}",
        json!({"ready":true,"prepared_seconds":t.elapsed().as_secs_f64()})
    );
    std::panic::set_hook(Box::new(|_| {}));
    for line in std::io::stdin().lock().lines() {
        let path: String = serde_json::from_str(&line.unwrap()).unwrap();
        let accepted = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            verify(&key, &read_fixed(&path, PUB + FRAME), false)
        }))
        .is_ok();
        println!("{}", json!({"accepted":accepted}));
    }
}
#[derive(Deserialize)]
struct Request {
    #[serde(rename = "Q")]
    q: Vec<i8>,
    #[serde(rename = "Path")]
    path: PathBuf,
}
fn take32(s: &[u8]) -> usize {
    u32::from_le_bytes(s[..4].try_into().unwrap()) as usize
}
// The native partitioner can legitimately need more rows than this profile.
// Consume its entire reply without allocating outside our proof budget.
fn certificate_rows(input: &mut impl Read, k: usize) -> Option<Vec<u8>> {
    assert!((1..=N).contains(&k));
    if k > K {
        let len = (24 * k) as u64;
        let mut limited = input.take(len);
        assert_eq!(
            std::io::copy(&mut limited, &mut std::io::sink()).unwrap(),
            len
        );
        return None;
    }
    let mut rows = vec![0; 24 * k];
    input.read_exact(&mut rows).unwrap();
    Some(rows)
}
struct Certificate {
    raw: Vec<u8>,
    rows: Vec<u8>,
    #[cfg(feature = "compact")]
    gaps: Vec<i64>,
    #[cfg(feature = "compact")]
    cut: u64,
}

#[cfg(feature = "compact")]
fn read_gaps(pipe: &mut impl Read, count: usize) -> Vec<i64> {
    let mut bytes = vec![0; 4 * count];
    pipe.read_exact(&mut bytes).unwrap();
    let mut gaps = vec![0; count];
    gaps.par_chunks_mut(8192)
        .zip(bytes.par_chunks(4 * 8192))
        .for_each(|(out, data)| {
            for (v, a) in out.iter_mut().zip(data.chunks_exact(4)) {
                *v = i64::from(i32::from_le_bytes(a.try_into().unwrap()));
                assert!(v.unsigned_abs() <= GAP);
            }
        });
    gaps
}

fn query(p: &mut Child, orig: &[u8], q: &[i8], roots: [D; 2]) -> Option<Certificate> {
    if q.len() != DIM || !moment::admitted(&q.iter().map(|v| *v as u8 ^ 128).collect::<Vec<_>>()) {
        return None;
    }
    #[cfg(not(feature = "compact"))]
    let mut msg = vec![b'q'];
    #[cfg(feature = "compact")]
    let mut msg = {
        // Specify the budget so that no gap bytes follow an over-capacity reply.
        let mut request = vec![b'g'];
        request.extend((K as u32).to_le_bytes());
        request
    };
    msg.extend(q.iter().map(|v| (*v as u8) ^ 128));
    let pipe = p.stdin.as_mut().unwrap();
    pipe.write_all(&msg).unwrap();
    pipe.flush().unwrap();
    let pipe = p.stdout.as_mut().unwrap();
    let mut header = [0; 424];
    pipe.read_exact(&mut header).unwrap();
    let k = take32(&header[420..]);
    let rows = certificate_rows(pipe, k)?;
    let mut raw = Vec::with_capacity(PUB);
    raw.extend(roots[0]);
    raw.extend(roots[1]);
    raw.extend(q.iter().map(|x| *x as u8));
    raw.extend(100u32.to_le_bytes());
    for id in header[4..404].chunks_exact(4) {
        let i = take32(id);
        raw.extend(id);
        raw.extend(orig[i * DIM..(i + 1) * DIM].iter().map(|x| x ^ 128));
    }
    Some(Certificate {
        raw,
        rows,
        #[cfg(feature = "compact")]
        cut: take32(&header) as u64,
        #[cfg(feature = "compact")]
        gaps: read_gaps(pipe, N),
    })
}
struct Server {
    worker: Child,
    #[cfg(feature = "compact")]
    audit_gaps: bool,
    original: Vec<u8>,
    ordered: Vec<u8>,
    reg: Reg,
    key: artemis::Key,
    params: Cfg,
    mt: M,
    fft: Dft,
}
impl Server {
    fn request(&mut self, req: Request) {
        let start = Instant::now();
        let Some(certificate) = query(&mut self.worker, &self.original, &req.q, self.key.roots)
        else {
            println!("{}", json!({"accepted":false}));
            return;
        };
        let route = start.elapsed().as_secs_f64();
        // Retry with a completely new prover tape and both new commitments.
        // No partial proof or retry metadata is sent. Two failed attempts
        // have ideal probability below 2^-275.
        for _ in 0..2 {
            if self.attempt(&req, &certificate, start, route) {
                return;
            }
        }
        println!("{}", json!({"accepted":false}));
    }
    fn attempt(
        &mut self,
        req: &Request,
        certificate: &Certificate,
        start: Instant,
        route: f64,
    ) -> bool {
        let mut tick = Instant::now();
        let mut step = || {
            let e = tick.elapsed().as_secs_f64();
            tick = Instant::now();
            e
        };
        let mut rng = fresh();
        let raw = &certificate.raw;
        let rows = &certificate.rows;
        let answers = self.reg.answer(raw);
        let s = validate(raw, self.key.roots[0], &answers);
        let secret = artemis::Secret::draw(&mut rng);
        let mut w = moment::witness(rows, secret.tail(), &mut rng);
        #[cfg(not(feature = "compact"))]
        let gaps = moment::gaps(&self.ordered, &s);
        #[cfg(feature = "compact")]
        let gaps = {
            assert_eq!(certificate.cut, s.t);
            // Optional out-of-band check of every signed gap for diagnostics.
            if self.audit_gaps {
                assert_eq!(certificate.gaps, moment::gaps(&self.ordered, &s));
            }
            &certificate.gaps
        };
        let witness = step();
        let first = seed::commit(&w, Kind::Interval, &mut rng);
        let root = first.root;
        let mut ch = transcript(raw, self.key.roots, &self.params, root);
        let cubic = Cubic::draw(&mut ch);
        let precommit = step();
        let (p, cp) = cubic.prove(&mut ch, &w, gaps.as_slice());
        let cubic_s = step();
        let table = Table::new(&cp.path);
        table.fill(&mut w);
        let second = seed::commit(&w, Kind::Lookup, &mut rng);
        let lookup_root = second.root;
        bind_bytes(&mut ch, 105, &lookup_root);
        let lookup = Lookup::draw(&mut ch);
        lookup.fill(&mut w);
        let lookup_s = step();
        let projection = artemis::Projection::new(&cp.path);
        projection.write(gaps.as_slice(), &mut w[Z..Z + artemis::CELLS]);
        #[cfg(not(feature = "compact"))]
        drop(gaps);
        let projection_s = step();
        let prover = HidingWhirProver::new(&self.params, &self.fft, &self.mt);
        let (cap, data) = prover.commit(Poly::new(w), &mut ch, &mut rng);
        let commit = step();
        let (seed, probe) = first.open(&mut ch);
        let (post, post_probe) = second.open(&mut ch);
        let early = [probe, post_probe];
        let w = data.message.as_slice();
        let (auth, weights) = artemis::prove(
            &mut ch,
            &self.key,
            &s,
            &w[Z..Z + artemis::CELLS],
            &projection,
            secret,
            &mut rng,
        );
        if !auth.supported() {
            return false;
        }
        let authentication = step();
        let quad = Quad::draw(&mut ch);
        let (q, qp) = quad.prove(
            &mut ch,
            w,
            s.h,
            #[cfg(not(feature = "compact"))]
            &lookup,
            cubic.r,
            p.terminal[0],
            &cp.path,
        );
        let gates = [p, q];
        let sumcheck = step();
        #[cfg(feature = "compact")]
        let check = packed::Check::draw(&mut ch);
        #[cfg(feature = "compact")]
        let (product, trace) = check.prove(&mut ch, w, &lookup, &table);
        let grouped_lookup = if cfg!(feature = "compact") {
            step()
        } else {
            0.0
        };
        let c = Claims {
            #[cfg(feature = "compact")]
            product: (&check, &product, &trace),
            h: s.h,
            cubic: &cubic,
            quad: &quad,
            lookup: &lookup,
            table: &table,
            gates: &gates,
            paths: &[cp, qp],
            early: &early,
        };
        let bound = Linear::new(&mut ch, c, weights).prover(w);
        let linear = step();
        let opening = prover
            .prove_relation(data, &bound, vec![], &mut ch, &mut rng)
            .unwrap();
        drop(bound);
        let whir = step();
        let proof = Proof {
            root,
            lookup_root,
            post,
            cap,
            answers,
            seed,
            auth,
            gates,
            #[cfg(feature = "compact")]
            product,
            opening,
        };
        let size = bincode::serialized_size;
        let payload = size(&proof).unwrap();
        let gate_bytes = bincode::serialized_size(&proof.gates).unwrap();
        #[cfg(feature = "compact")]
        let gate_bytes = gate_bytes + bincode::serialized_size(&proof.product).unwrap();
        let sections = [
            bincode::serialized_size(&proof.answers).unwrap(),
            bincode::serialized_size(&proof.auth).unwrap(),
            gate_bytes,
            bincode::serialized_size(&proof.opening).unwrap(),
            bincode::serialized_size(&proof.seed).unwrap(),
            bincode::serialized_size(&proof.post).unwrap(),
        ];
        let packet = frame(raw, &proof);
        fs::File::create_new(&req.path)
            .unwrap()
            .write_all(&packet)
            .unwrap();
        drop(proof);
        let serialize = step();
        println!(
            "{}",
            json!({"accepted":true,"bytes":packet.len(),"proof_bytes":FRAME,"payload":payload,"section_bytes":sections,"intervals":rows.len()/24,"strict":s.h,"threshold":s.t,"seconds":start.elapsed().as_secs_f64(),"times":{"route":route,"witness":witness,"precommit":precommit,"cubic":cubic_s,"lookup":lookup_s,"projection":projection_s,"linear":linear,"commit":commit,"auth":authentication,"sumcheck":sumcheck,"grouped_lookup":grouped_lookup,"whir_main":whir,"serialize":serialize}})
        );
        true
    }
}
pub fn service(a: &[String]) {
    let start = Instant::now();
    let (original, ordered) = database::rows(Path::new(&a[2]));
    moment::check_bounds(&ordered);
    let d = Path::new(&a[3]);
    let key = artemis::Key::read(&d.join("art/vk"), Some(&d.join("art")));
    let reg = Reg::read(&d.parent().unwrap().join("anchor"), key.roots[0]);
    let params = cfg(LOG);
    let ids = database::pinned(Path::new(&a[2]), "ids.bin", option_env!("IDS_PIN").unwrap());
    assert_eq!(ids.len(), N * 4);
    let mut worker = Command::new(&a[4])
        .arg(&a[2])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut ready = [0];
    worker
        .stdout
        .as_mut()
        .unwrap()
        .read_exact(&mut ready)
        .unwrap();
    assert_eq!(ready, [b'R']);
    let mut server = Server {
        original,
        ordered,
        key,
        reg,
        worker,
        #[cfg(feature = "compact")]
        audit_gaps: std::env::var_os("NAP_AUDIT_GAPS").is_some(),
        params,
        mt: M::new(Sha, Sha, 0),
        fft: Dft::default(),
    };
    println!(
        "{}",
        json!({"ready":true,"kernel_pid":server.worker.id(),"compact":cfg!(feature = "compact"),"audit_gaps":cfg!(feature = "compact") && std::env::var_os("NAP_AUDIT_GAPS").is_some(),"workers":rayon::current_num_threads(),"whir_elements":SIZE,"interval_slots":K,"prepared_seconds":start.elapsed().as_secs_f64()})
    );
    for line in std::io::stdin().lock().lines() {
        server.request(serde_json::from_str(&line.unwrap()).unwrap());
    }
    drop(server.worker.stdin.take());
    assert!(server.worker.wait().unwrap().success());
}

pub fn geometry() {
    let c = cfg(LOG);
    for i in 0..=c.inner.n_rounds() {
        let p = if i == c.inner.n_rounds() {
            c.inner.final_round_config()
        } else {
            c.inner.round_parameters[i].clone()
        };
        let h = p.domain_size >> p.folding_factor;
        let bits = -((1.05
            * ((((1usize << p.num_variables) + c.oracle_randomness[i]) as f64) / h as f64).sqrt())
        .log2())
            * p.num_queries as f64;
        println!(
            "{}",
            json!({"height":h,"vars":p.num_variables,"samples":p.num_queries,"coins":c.oracle_randomness[i],"nominal_bits":bits,"mask_queries":c.mask_queries,"frame":FRAME})
        );
        assert!(bits >= 136.0);
    }
}

#[cfg(test)]
#[path = "protocol_tests.rs"]
mod tests;
