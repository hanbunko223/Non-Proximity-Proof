use super::*;
use bincode::Options;
use database::*;
use layout::*;
use linear::{Claims, Linear};
use p3_whir::fiat_shamir::domain_separator::DomainSeparator;

use std::io::BufRead;

// See oracle_geometry for the maximum Merkle-frontier calculation.
const FRAME: usize = 624 * 1024;
#[derive(Serialize, Deserialize)]
struct Proof {
    root: D,
    cap: Cap,
    answers: Answers,
    seed: seed::Sample,
    auth: artemis::Proof,
    gate: quadratic::Transcript,
    opening: Opening,
}
fn transcript(raw: &[u8], vk: [D; 2], params: &Cfg, root: D) -> Ch {
    let mut initial = b"sift1m/bruteforce/whir/singletons/v1/".to_vec();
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
    let lookup = Lookup::draw(&mut ch);
    let projection = artemis::Projection::new(&lookup.point);
    ch.observe(p.cap.clone());
    let early = seed::verify(&mut ch, p.root, &p.seed);
    let auth = artemis::verify(&mut ch, key, &s, &p.auth, &projection);
    let checks = Checks::draw(&mut ch);
    let trace = quadratic::replay(&mut ch, &p.gate, QLOG);
    let c = Claims {
        h: s.h,
        lookup: &lookup,
        checks: &checks,
        gate: &p.gate,
        trace: &trace,
        early,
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
struct Server {
    rows: search::Rows,
    reg: Reg,
    key: artemis::Key,
    params: Cfg,
    mt: M,
    fft: Dft,
}
impl Server {
    fn request(&mut self, req: Request) {
        let start = Instant::now();
        let scan = self.rows.query(&req.q);
        let route = start.elapsed().as_secs_f64();
        for _ in 0..2 {
            if self.attempt(&req, &scan, start, route) {
                return;
            }
        }
        println!("{}", json!({"accepted":false}));
    }
    fn attempt(&mut self, req: &Request, scan: &search::Scan, start: Instant, route: f64) -> bool {
        let mut tick = Instant::now();
        let mut step = || {
            let e = tick.elapsed().as_secs_f64();
            tick = Instant::now();
            e
        };
        let mut rng = fresh();
        let raw = scan.raw.as_slice();
        let answers = self.reg.answer(raw);
        let s = validate(raw, self.key.roots[0], &answers);
        let secret = artemis::Secret::draw(&mut rng);
        assert_eq!(s.t, scan.cutoff);
        let mut w = layout::witness(&scan.gaps, s.h, secret.tail(), &mut rng);
        let witness = step();
        let first = seed::commit(&w, &mut rng);
        let root = first.root;
        let mut ch = transcript(raw, self.key.roots, &self.params, root);
        let precommit = step();
        let lookup = Lookup::draw(&mut ch);
        lookup.fill(&mut w);
        let lookup_s = step();
        let projection = artemis::Projection::new(&lookup.point);
        projection.write(&scan.gaps, &mut w[Z..Z + artemis::CELLS]);
        let projection_s = step();
        let prover = HidingWhirProver::new(&self.params, &self.fft, &self.mt);
        let (cap, data) = prover.commit(Poly::new(w), &mut ch, &mut rng);
        let commit = step();
        let (seed, early) = first.open(&mut ch);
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
        let checks = Checks::draw(&mut ch);
        let (gate, trace) = checks.prove(&mut ch, w, &lookup);
        let sumcheck = step();
        let c = Claims {
            h: s.h,
            lookup: &lookup,
            checks: &checks,
            gate: &gate,
            trace: &trace,
            early,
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
            cap,
            answers,
            seed,
            auth,
            gate,
            opening,
        };
        let size = bincode::serialized_size;
        let payload = size(&proof).unwrap();
        let sections = [
            bincode::serialized_size(&proof.answers).unwrap(),
            bincode::serialized_size(&proof.auth).unwrap(),
            bincode::serialized_size(&proof.gate).unwrap(),
            bincode::serialized_size(&proof.opening).unwrap(),
            bincode::serialized_size(&proof.seed).unwrap(),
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
            json!({
                "accepted":true, "bytes":packet.len(), "proof_bytes":FRAME,
                "payload":payload, "section_bytes":sections, "records":N, "intervals":N,
                "checked_points":N, "skipped_points":0, "padded_rows":W,
                "whir_elements":SIZE, "rayon_workers":rayon::current_num_threads(),
                "strict":s.h, "threshold":s.t, "seconds":start.elapsed().as_secs_f64(),
                "times":{
                    "route":route, "witness":witness, "precommit":precommit,
                    "lookup":lookup_s, "projection":projection_s, "linear":linear,
                    "commit":commit, "auth":authentication, "sumcheck":sumcheck,
                    "whir_main":whir, "serialize":serialize
                }
            })
        );
        true
    }
}
pub fn service(a: &[String]) {
    let start = Instant::now();
    let rows = search::Rows::read(Path::new(&a[2]));
    let d = Path::new(&a[3]);
    let key = artemis::Key::read(&d.join("art/vk"), Some(&d.join("art")));
    let reg = Reg::read(&d.join("anchor"), key.roots[0]);
    let mut server = Server {
        rows,
        key,
        reg,
        params: cfg(LOG),
        mt: M::new(Sha, Sha, 0),
        fft: Dft::default(),
    };
    println!(
        "{}",
        json!({"ready":true,"prepared_seconds":start.elapsed().as_secs_f64()})
    );
    for line in std::io::stdin().lock().lines() {
        server.request(serde_json::from_str(&line.unwrap()).unwrap());
    }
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
