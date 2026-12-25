use super::*;
use bincode::Options;
use database::*;
use gates::{Cubic, Quad};
use linear::{Claims, Linear};
use moment::*;
use p3_whir::fiat_shamir::domain_separator::DomainSeparator;
use seed::Kind;
use std::io::BufRead;

const FRAME: usize = if LG == 15 { 640 * 1024 } else { 832 * 1024 };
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
    opening: Opening,
}
fn transcript(raw: &[u8], vk: [D; 2], params: &Cfg, root: D) -> Ch {
    let mut initial = DOMAIN.to_vec();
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
    let c = Claims {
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
fn query(idx: &index::Index, orig: &[u8], q: &[i8]) -> (Vec<u8>, search::Cover) {
    assert_eq!(q.len(), 128);
    let qq: Vec<_> = q.iter().map(|&v| v as u8 ^ 128).collect();
    let c = idx.search(&qq, true);
    let mut raw = Vec::with_capacity(PUB);
    for digest in [database::CD, database::CF] {
        for i in (0..64).step_by(2) {
            raw.push(u8::from_str_radix(&digest[i..i + 2], 16).unwrap());
        }
    }
    raw.extend(q.iter().map(|&v| v as u8));
    raw.extend(100u32.to_le_bytes());
    for &id in &c.answers {
        let i = id as usize;
        raw.extend(id.to_le_bytes());
        raw.extend(orig[i * 128..][..128].iter().map(|x| x ^ 128));
    }
    (raw, c)
}
struct Server {
    idx: index::Index,
    original: Vec<u8>,
    reg: Reg,
    key: artemis::Key,
    params: Cfg,
    mt: M,
    fft: Dft,
}
impl Server {
    fn request(&mut self, req: Request) {
        let start = Instant::now();
        let (raw, cover) = query(&self.idx, &self.original, &req.q);
        let route = start.elapsed().as_secs_f64();
        if cover.rows.len() > K {
            println!(
                "{}",
                json!({"accepted":false,"capacity":K,"needed":cover.rows.len()})
            );
            return;
        }
        for _ in 0..2 {
            if self.attempt(&req, &raw, &cover, start, route) {
                return;
            }
        }
        println!("{}", json!({"accepted":false}));
    }
    fn attempt(
        &mut self,
        req: &Request,
        raw: &[u8],
        cover: &search::Cover,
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
        let answers = self.reg.answer(raw);
        let s = validate(raw, self.key.roots[0], &answers);
        let secret = artemis::Secret::draw(&mut rng);
        assert_eq!(s.t, cover.stats.threshold as u64);
        assert_eq!(s.h, cover.stats.strict);
        let mut w = moment::witness(cover, secret.tail(), &mut rng);
        let gaps = &cover.gaps;
        let witness = step();
        let first = seed::commit(&w, Kind::Interval, &mut rng);
        let root = first.root;
        let mut ch = transcript(raw, self.key.roots, &self.params, root);
        let cubic = Cubic::draw(&mut ch);
        let precommit = step();
        let (p, cp) = cubic.prove(&mut ch, &w, &gaps);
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
        projection.write(&gaps, &mut w[Z..Z + artemis::CELLS]);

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
        let (q, qp) = quad.prove(&mut ch, w, s.h, &lookup, cubic.r, p.terminal[0], &cp.path);
        let gates = [p, q];
        let sumcheck = step();
        let c = Claims {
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
            opening,
        };
        let size = bincode::serialized_size;
        let payload = size(&proof).unwrap();
        let sections = [
            bincode::serialized_size(&proof.answers).unwrap(),
            bincode::serialized_size(&proof.auth).unwrap(),
            bincode::serialized_size(&proof.gates).unwrap(),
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
            json!({"accepted":true,"bytes":packet.len(),"proof_bytes":FRAME,"payload":payload,"section_bytes":sections,"intervals":cover.stats.intervals,"records":cover.stats.records,"tree":cover.stats,"strict":s.h,"threshold":s.t,"seconds":start.elapsed().as_secs_f64(),"times":{"route":route,"witness":witness,"precommit":precommit,"cubic":cubic_s,"lookup":lookup_s,"projection":projection_s,"linear":linear,"commit":commit,"auth":authentication,"sumcheck":sumcheck,"whir_main":whir,"serialize":serialize}})
        );
        true
    }
}
pub fn service(a: &[String]) {
    let start = Instant::now();
    let original = index::original();
    let d = Path::new(&a[2]);
    let idx = index::Index::read(d, &original, true);
    idx.audit(&original);
    moment::check_bounds(&idx.ordered);
    let key = artemis::Key::read(&d.join("vk"), Some(d));
    let reg = Reg::read(Path::new(&a[3]), key.roots[0]);
    let mut server = Server {
        original,
        idx,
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
