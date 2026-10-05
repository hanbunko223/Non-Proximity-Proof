use accumulator::group::{
    ElemFrom, ElemToBytes, Group, Rsa2048 as G, Rsa2048Elem, UnknownOrderGroup,
};
use ark_bls12_381::{Bls12_381 as E, Fr, G1Affine, G1Projective as P};
use ark_crypto_primitives::prf::blake2s::constraints::evaluate_blake2s;
use ark_ec::{AffineCurve, ProjectiveCurve};
use ark_ff::{PrimeField, UniformRand, Zero};
use ark_r1cs_std::{
    alloc::AllocVar, bits::ToBitsGadget, boolean::Boolean, eq::EqGadget, fields::fp::FpVar,
};
use ark_relations::r1cs::{
    ConstraintSynthesizer, ConstraintSystem, ConstraintSystemRef, SynthesisError,
};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use blake2::{Blake2s, Digest};
use cpsnarks_set::{
    commitments::{integer::IntegerCommitment, pedersen::PedersenCommitment, Commitment},
    parameters::Parameters,
    protocols::{
        hash_to_prime::{snark_range, CRSHashToPrime},
        membership::{
            self,
            transcript::{TranscriptProverChannel, TranscriptVerifierChannel},
            Protocol, Statement, Witness,
        },
        modeq, root,
    },
    utils::bigint_to_integer,
};
use merlin::Transcript;
use rand::{rngs::OsRng, RngCore};
use rayon::prelude::*;
use rug::{
    integer::{IsPrime, Order},
    rand::RandState,
    Integer,
};
use serde_json::{json, Value};
use std::{
    cell::RefCell,
    fs,
    io::{Cursor, Read},
    path::PathBuf,
    time::Instant,
};
type HP = snark_range::Protocol<E>;
type Mem = Protocol<G, P, HP>;
type MemProof = membership::Proof<G, P, HP>;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const DOMAIN: &[u8] = b"proximity-cpsnark-row-v1\0";
fn art() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("artifacts")
}
fn params() -> Parameters {
    Parameters::from_curve::<Fr>().unwrap().0
}
fn rss() -> f64 {
    let mut r = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    (unsafe {
        libc::getrusage(libc::RUSAGE_SELF, r.as_mut_ptr());
        r.assume_init().ru_maxrss as f64
    }) / 1073741824.0
}
struct CryptoGmp;
impl rug::rand::RandGen for CryptoGmp {
    fn gen(&mut self) -> u32 {
        OsRng.next_u32()
    }
}
fn rng_integer() -> RandState<'static> {
    RandState::new_custom_boxed(Box::new(CryptoGmp))
}

fn hash(bytes: &[u8]) -> Vec<u8> {
    let mut h = Blake2s::new();
    h.update(bytes);
    h.finalize().to_vec()
}
fn representative(v: &[u8], counter: u32) -> Integer {
    let mut bytes = DOMAIN.to_vec();
    bytes.extend(counter.to_le_bytes());
    bytes.extend(v);
    let mut e = Integer::from_digits(&hash(&bytes), Order::Lsf);
    e.keep_bits_mut(params().hash_to_prime_bits as u32);
    e.set_bit(params().hash_to_prime_bits as u32 - 1, true);
    e.set_bit(0, true);
    e
}
fn prime(v: &[u8]) -> (Integer, u32) {
    for i in 0..u32::MAX {
        let e = representative(v, i);
        if e.is_probably_prime(64) != IsPrime::No {
            return (e, i);
        }
    }
    panic!("counter exhausted")
}
fn fr(e: &Integer) -> Fr {
    Fr::from_le_bytes_mod_order(&e.to_digits::<u8>(Order::Lsf))
}
fn read_db() -> Result<(Vec<Vec<u8>>, Vec<u8>)> {
    let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../data/sift_100k_1k");
    fn parse(s: &str) -> Vec<Vec<u8>> {
        s.lines()
            .filter(|s| !s.trim().is_empty())
            .map(|l| {
                let v = l
                    .split_whitespace()
                    .map(|x| {
                        let n = x.parse::<i16>().unwrap();
                        assert!((-128..=127).contains(&n));
                        (n + 128) as u8
                    })
                    .collect::<Vec<_>>();
                assert_eq!(v.len(), 128);
                v
            })
            .collect()
    }
    let db = parse(&fs::read_to_string(data.join("database_centered.txt"))?);
    assert_eq!(db.len(), 100000);
    let q = parse(&fs::read_to_string(data.join("queries_centered.txt"))?)[0].clone();
    Ok((db, q))
}
fn distance(v: &[u8], q: &[u8]) -> u64 {
    v.iter()
        .zip(q)
        .map(|(a, b)| {
            let d = *a as i64 - *b as i64;
            (d * d) as u64
        })
        .sum()
}
#[derive(Clone)]
struct Circuit {
    v: Option<Vec<u8>>,
    counter: Option<u32>,
    query: Option<Vec<u8>>,
    radius: Option<u64>,
}
fn bits_value(
    cs: ConstraintSystemRef<Fr>,
    value: Option<u64>,
    n: usize,
) -> std::result::Result<(FpVar<Fr>, Vec<Boolean<Fr>>), SynthesisError> {
    let mut bits = Vec::new();
    let mut f = FpVar::Constant(Fr::zero());
    let mut power = Fr::from(1u64);
    for i in 0..n {
        let b = Boolean::new_witness(cs.clone(), || {
            value
                .map(|v| (v >> i) & 1 == 1)
                .ok_or(SynthesisError::AssignmentMissing)
        })?;
        f += FpVar::from(b.clone()) * power;
        power = power + power;
        bits.push(b);
    }
    Ok((f, bits))
}
impl ConstraintSynthesizer<Fr> for Circuit {
    fn generate_constraints(
        self,
        cs: ConstraintSystemRef<Fr>,
    ) -> std::result::Result<(), SynthesisError> {
        let e = FpVar::new_input(cs.clone(), || match (&self.v, self.counter) {
            (Some(v), Some(c)) => Ok(fr(&representative(v, c))),
            _ => Err(SynthesisError::AssignmentMissing),
        })?;
        let mut q = Vec::new();
        for j in 0..128 {
            q.push(FpVar::new_input(cs.clone(), || {
                self.query
                    .as_ref()
                    .map(|v| Fr::from(v[j] as u64))
                    .ok_or(SynthesisError::AssignmentMissing)
            })?);
        }
        let r = FpVar::new_input(cs.clone(), || {
            self.radius
                .map(Fr::from)
                .ok_or(SynthesisError::AssignmentMissing)
        })?;
        let mut hash_bits = DOMAIN
            .iter()
            .flat_map(|b| (0..8).map(move |i| Boolean::constant(b >> i & 1 == 1)))
            .collect::<Vec<_>>();
        let (_, counter_bits) = bits_value(cs.clone(), self.counter.map(|v| v as u64), 32)?;
        hash_bits.extend(counter_bits);
        let mut sum = FpVar::Constant(Fr::zero());
        for j in 0..128 {
            let (v, bits) = bits_value(cs.clone(), self.v.as_ref().map(|v| v[j] as u64), 8)?;
            hash_bits.extend(bits);
            let (qb, _) = bits_value(cs.clone(), self.query.as_ref().map(|v| v[j] as u64), 8)?;
            qb.enforce_equal(&q[j])?;
            let delta = v - &q[j];
            sum += &delta * &delta;
        }
        let words = evaluate_blake2s(&hash_bits)?;
        let mut result = words
            .iter()
            .flat_map(|w| w.to_bits_le())
            .collect::<Vec<_>>();
        let mu = params().hash_to_prime_bits as usize;
        result.truncate(mu);
        result[0] = Boolean::constant(true);
        result[mu - 1] = Boolean::constant(true);
        let mut computed = FpVar::Constant(Fr::zero());
        let mut pow = Fr::from(1u64);
        for b in result {
            computed += FpVar::from(b) * pow;
            pow = pow + pow;
        }
        computed.enforce_equal(&e)?;
        let slack = match (&self.v, &self.query, self.radius) {
            (Some(v), Some(q), Some(r)) => Some(r.wrapping_sub(distance(v, q))),
            _ => None,
        };
        let (s, _) = bits_value(cs.clone(), slack, 23)?;
        (&sum + s).enforce_equal(&r)?;
        let (rr, _) = bits_value(cs, self.radius, 23)?;
        rr.enforce_equal(&r)?;
        Ok(())
    }
}
fn empty_circuit() -> Circuit {
    Circuit {
        v: None,
        counter: None,
        query: None,
        radius: None,
    }
}
fn write_canonical<T: CanonicalSerialize>(name: &str, x: &T) -> Result<()> {
    let mut b = Vec::new();
    x.serialize(&mut b)?;
    fs::write(art().join(name), b)?;
    Ok(())
}
fn read_canonical<T: CanonicalDeserialize>(name: &str) -> Result<T> {
    let b = fs::read(art().join(name))?;
    let mut c = Cursor::new(b.as_slice());
    let x = T::deserialize(&mut c)?;
    if c.position() != b.len() as u64 {
        return Err("trailing bytes".into());
    }
    Ok(x)
}
fn write_json(name: &str, v: &Value) -> Result<()> {
    fs::write(art().join(name), serde_json::to_vec_pretty(v)?)?;
    Ok(())
}
fn read_json(name: &str) -> Result<Value> {
    Ok(serde_json::from_slice(&fs::read(art().join(name))?)?)
}
fn rsa_json(x: &Rsa2048Elem) -> Value {
    json!(Integer::from_digits(&G::elem_to_bytes(x), Order::MsfBe).to_string())
}
fn from_rsa(x: &Value) -> Rsa2048Elem {
    G::elem(Integer::from_str_radix(x.as_str().unwrap(), 10).unwrap())
}
fn setup() -> Result<()> {
    fs::create_dir_all(art())?;
    let (db, q) = read_db()?;
    let t = Instant::now();
    let (index, dist) = db
        .iter()
        .enumerate()
        .map(|(i, v)| (i, distance(v, &q)))
        .min_by_key(|x| x.1)
        .unwrap();
    let search = t.elapsed().as_secs_f64();
    assert_eq!((index, dist), (12464, 30863));
    let t = Instant::now();
    let reps = db.par_iter().map(|v| prime(v)).collect::<Vec<_>>();
    let prime_sec = t.elapsed().as_secs_f64();
    eprintln!("Representatives generated in {prime_sec:.3}s");
    // Private preprocessing cache: one fixed-width representative/counter per row.
    let mut cache = Vec::with_capacity(reps.len() * 36);
    for (e, counter) in &reps {
        let mut bytes = e.to_digits::<u8>(Order::Lsf);
        bytes.resize(32, 0);
        cache.extend(bytes);
        cache.extend(counter.to_le_bytes());
    }
    fs::write(art().join("representatives.bin"), cache)?;
    let mut seen = std::collections::HashMap::new();
    let mut primes = Vec::new();
    for (i, (e, _)) in reps.iter().enumerate() {
        if let Some(&old) = seen.get(e) {
            assert_eq!(db[old], db[i], "representative collision")
        } else {
            seen.insert(e.clone(), i);
            primes.push(e.clone());
        }
    }
    let t = Instant::now();
    while primes.len() > 1 {
        primes = primes
            .par_chunks(2)
            .map(|a| {
                if a.len() == 2 {
                    Integer::from(&a[0] * &a[1])
                } else {
                    a[0].clone()
                }
            })
            .collect();
    }
    let product = primes.pop().unwrap();
    let product_sec = t.elapsed().as_secs_f64();
    fs::write(
        art().join("product.bin"),
        product.to_digits::<u8>(Order::Lsf),
    )?;
    let t = Instant::now();
    let acc = G::exp(&G::unknown_order_elem(), &product);
    let acc_sec = t.elapsed().as_secs_f64();
    eprintln!("Accumulator committed in {acc_sec:.3}s");
    let t = Instant::now();
    let exp = Integer::from(&product / &reps[index].0);
    let w = G::exp(&G::unknown_order_elem(), &exp);
    let witness_sec = t.elapsed().as_secs_f64();
    assert_eq!(G::exp(&w, &reps[index].0), acc);
    let mut r1 = rng_integer();
    let mut r2 = OsRng;
    let t = Instant::now();
    let protocol = Mem::setup(&params(), &mut r1, &mut r2).map_err(|e| format!("{e:?}"))?;
    let mem_setup = t.elapsed().as_secs_f64();
    write_canonical(
        "membership.pk",
        &protocol.crs.crs_hash_to_prime.hash_to_prime_parameters,
    )?;
    write_canonical(
        "pedersen_g.bin",
        &protocol
            .crs
            .crs_modeq
            .pedersen_commitment_parameters
            .g
            .into_affine(),
    )?;
    write_canonical(
        "pedersen_h.bin",
        &protocol
            .crs
            .crs_modeq
            .pedersen_commitment_parameters
            .h
            .into_affine(),
    )?;
    let t = Instant::now();
    let ped = &protocol.crs.crs_modeq.pedersen_commitment_parameters;
    let mut bases = vec![P::rand(&mut r2).into_affine(), ped.g.into_affine()];
    for _ in 0..129 {
        bases.push(P::rand(&mut r2).into_affine());
    }
    bases.push(ped.h.into_affine());
    let pk: legogro16::ProvingKey<E> =
        legogro16::generate_random_parameters(empty_circuit(), &bases, &mut r2)?;
    let dist_setup = t.elapsed().as_secs_f64();
    write_canonical("distance.pk", &pk)?;
    write_canonical("distance.vk", &pk.vk)?;
    write_json(
        "snapshot.json",
        &json!({"version":"proximity-cpsnark-v1","n":100000,"query":q,"radius":49460,"accumulator":rsa_json(&acc),"integer_g":rsa_json(&protocol.crs.crs_modeq.integer_commitment_parameters.g),"integer_h":rsa_json(&protocol.crs.crs_modeq.integer_commitment_parameters.h)}),
    )?;
    write_json(
        "private_witness.json",
        &json!({"vector":db[index],"counter":reps[index].1,"prime":reps[index].0.to_string(),"witness":rsa_json(&w)}),
    )?;
    let cs = ConstraintSystem::<Fr>::new_ref();
    Circuit {
        v: Some(db[index].clone()),
        counter: Some(reps[index].1),
        query: Some(q.clone()),
        radius: Some(49460),
    }
    .generate_constraints(cs.clone())?;
    assert!(cs.is_satisfied()?);
    let m = json!({"prime_generation_sec":prime_sec,"product_tree_sec":product_sec,"commitment_sec":acc_sec,"membership_witness_sec":witness_sec,"membership_crs_sec":mem_setup,"distance_crs_sec":dist_setup,"search_sec":search,"distance_constraints":cs.num_constraints(),"representative_bits":params().hash_to_prime_bits,"rsa_bits":2048,"unique_rows":seen.len(),"selected_index":index,"distance_squared":dist,"peak_ram_gib":rss()});
    write_json("setup.json", &m)?;
    println!("{m}");
    Ok(())
}
fn load_protocol(st: &Value) -> Result<Mem> {
    let p = params();
    let ic = IntegerCommitment::<G>::new(&from_rsa(&st["integer_g"]), &from_rsa(&st["integer_h"]));
    let ped = PedersenCommitment::new(
        &read_canonical::<G1Affine>("pedersen_g.bin")?.into_projective(),
        &read_canonical::<G1Affine>("pedersen_h.bin")?.into_projective(),
    );
    let crs = membership::CRS {
        parameters: p.clone(),
        crs_root: root::CRSRoot {
            parameters: p.clone(),
            integer_commitment_parameters: ic.clone(),
        },
        crs_modeq: modeq::CRSModEq {
            parameters: p.clone(),
            integer_commitment_parameters: ic,
            pedersen_commitment_parameters: ped.clone(),
        },
        crs_hash_to_prime: CRSHashToPrime {
            parameters: p,
            pedersen_commitment_parameters: ped,
            hash_to_prime_parameters: read_canonical("membership.pk")?,
        },
    };
    Ok(Mem::from_crs(&crs))
}
fn query(st: &Value) -> Vec<u8> {
    st["query"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as u8)
        .collect()
}
fn context(st: &Value, ce: &P) -> Vec<u8> {
    let mut b = serde_json::to_vec(st).unwrap();
    ce.into_affine().serialize(&mut b).unwrap();
    b
}
fn linked_verify(
    vk: &legogro16::VerifyingKey<E>,
    proof: &legogro16::Proof<E>,
    ce: &P,
    q: &[u8],
    radius: u64,
) -> bool {
    let mut expected = vk.link_bases[0].into_projective() + ce;
    for (j, b) in q.iter().enumerate() {
        expected += &vk.link_bases[2 + j].mul(Fr::from(*b as u64).into_repr());
    }
    expected += &vk.link_bases[130].mul(Fr::from(radius).into_repr());
    expected.into_affine() == proof.link_d
        && legogro16::verify_proof(&legogro16::prepare_verifying_key(vk), proof).unwrap_or(false)
}
fn verify(
    protocol: &Mem,
    st: &Value,
    ce: &P,
    mem: &MemProof,
    vk: &legogro16::VerifyingKey<E>,
    dist: &legogro16::Proof<E>,
) -> Result<()> {
    let tr = RefCell::new(Transcript::new(b"proximity-cpsnark-v1"));
    tr.borrow_mut()
        .append_message(b"statement", &context(st, ce));
    let mut ch = TranscriptProverChannel::new(&protocol.crs, &tr, mem);
    protocol
        .verify(
            &mut ch,
            &Statement {
                c_p: from_rsa(&st["accumulator"]),
                c_e_q: ce.clone(),
            },
        )
        .map_err(|e| format!("membership rejected: {e:?}"))?;
    if !linked_verify(vk, dist, ce, &query(st), st["radius"].as_u64().unwrap()) {
        return Err("distance/link rejected".into());
    }
    Ok(())
}
fn put_int(b: &mut Vec<u8>, x: &Integer) {
    b.push(if x < &0 { 1 } else { 0 });
    let bytes = x.clone().abs().to_digits::<u8>(Order::MsfBe);
    b.extend((bytes.len() as u32).to_le_bytes());
    b.extend(bytes);
}
fn get_int(c: &mut Cursor<&[u8]>) -> Result<Integer> {
    let mut sign = [0];
    c.read_exact(&mut sign)?;
    if sign[0] > 1 {
        return Err("invalid integer sign".into());
    }
    let mut n = [0; 4];
    c.read_exact(&mut n)?;
    let n = u32::from_le_bytes(n) as usize;
    if n > 16384 {
        return Err("oversized integer".into());
    }
    let mut b = vec![0; n];
    c.read_exact(&mut b)?;
    if n > 0 && b[0] == 0 {
        return Err("noncanonical integer".into());
    }
    let mut x = Integer::from_digits(&b, Order::MsfBe);
    if sign[0] == 1 {
        if x == 0 {
            return Err("negative zero".into());
        }
        x = -x;
    }
    Ok(x)
}
fn put_group(b: &mut Vec<u8>, x: &Rsa2048Elem) {
    put_int(b, &Integer::from_digits(&G::elem_to_bytes(x), Order::MsfBe));
}
fn get_group(c: &mut Cursor<&[u8]>) -> Result<Rsa2048Elem> {
    let x = get_int(c)?;
    let e = G::elem(x.clone());
    if x <= 0 || Integer::from_digits(&G::elem_to_bytes(&e), Order::MsfBe) != x {
        return Err("noncanonical RSA element".into());
    }
    Ok(e)
}
fn serialize(ce: &P, m: &MemProof, d: &legogro16::Proof<E>) -> Result<Vec<u8>> {
    let mut b = b"PCSPRX01".to_vec();
    ce.into_affine().serialize(&mut b)?;
    put_group(&mut b, &m.c_e);
    let r = &m.proof_root;
    put_group(&mut b, &r.message1.c_w);
    put_group(&mut b, &r.message1.c_r);
    for x in [
        &r.message2.alpha1,
        &r.message2.alpha2,
        &r.message2.alpha3,
        &r.message2.alpha4,
    ] {
        put_group(&mut b, x);
    }
    for x in [
        &r.message3.s_e,
        &r.message3.s_r,
        &r.message3.s_r_2,
        &r.message3.s_r_3,
        &r.message3.s_beta,
        &r.message3.s_delta,
    ] {
        put_int(&mut b, x);
    }
    let eq = &m.proof_modeq;
    put_group(&mut b, &eq.message1.alpha1);
    eq.message1.alpha2.into_affine().serialize(&mut b)?;
    put_int(&mut b, &eq.message2.s_e);
    put_int(&mut b, &eq.message2.s_r);
    eq.message2.s_r_q.serialize(&mut b)?;
    m.proof_hash_to_prime.serialize(&mut b)?;
    d.serialize(&mut b)?;
    Ok(b)
}
fn deserialize(b: &[u8]) -> Result<(P, MemProof, legogro16::Proof<E>)> {
    if b.len() > 1024 * 1024 || b.get(..8) != Some(b"PCSPRX01") {
        return Err("invalid proof header".into());
    }
    let mut c = Cursor::new(&b[8..]);
    let ce = G1Affine::deserialize(&mut c)?.into_projective();
    let c_e = get_group(&mut c)?;
    let message1 = root::Message1 {
        c_w: get_group(&mut c)?,
        c_r: get_group(&mut c)?,
    };
    let message2 = root::Message2 {
        alpha1: get_group(&mut c)?,
        alpha2: get_group(&mut c)?,
        alpha3: get_group(&mut c)?,
        alpha4: get_group(&mut c)?,
    };
    let message3 = root::Message3 {
        s_e: get_int(&mut c)?,
        s_r: get_int(&mut c)?,
        s_r_2: get_int(&mut c)?,
        s_r_3: get_int(&mut c)?,
        s_beta: get_int(&mut c)?,
        s_delta: get_int(&mut c)?,
    };
    let proof_root = root::Proof {
        message1,
        message2,
        message3,
    };
    let message1 = modeq::Message1 {
        alpha1: get_group(&mut c)?,
        alpha2: G1Affine::deserialize(&mut c)?.into_projective(),
    };
    let message2 = modeq::Message2 {
        s_e: get_int(&mut c)?,
        s_r: get_int(&mut c)?,
        s_r_q: Fr::deserialize(&mut c)?,
    };
    let proof_modeq = modeq::Proof { message1, message2 };
    let proof_hash_to_prime = legogro16::Proof::deserialize(&mut c)?;
    let dist = legogro16::Proof::deserialize(&mut c)?;
    if c.position() != b.len() as u64 - 8 {
        return Err("trailing proof bytes".into());
    }
    Ok((
        ce,
        MemProof {
            c_e,
            proof_root,
            proof_modeq,
            proof_hash_to_prime,
        },
        dist,
    ))
}
fn run() -> Result<()> {
    let cmd = std::env::args().nth(1).unwrap_or("bench".into());
    if cmd == "setup" {
        return setup();
    }
    if cmd == "circuit-test" {
        let (db, q) = read_db()?;
        let v = db[12464].clone();
        let (e, counter) = prime(&v);
        for (r, expected) in [(49460, true), (30863, true), (30862, false)] {
            let cs = ConstraintSystem::<Fr>::new_ref();
            Circuit {
                v: Some(v.clone()),
                counter: Some(counter),
                query: Some(q.clone()),
                radius: Some(r),
            }
            .generate_constraints(cs.clone())?;
            assert_eq!(cs.is_satisfied()?, expected);
        }
        println!("CPSNARK representative/circuit agreement, inclusive distance and rejection passed ({} bits)",e.significant_bits());
        return Ok(());
    }
    let st = if let Some(path) = std::env::args().nth(2) {
        serde_json::from_slice::<Value>(&fs::read(path)?)?
    } else {
        read_json("snapshot.json")?
    };
    if st["version"] != "proximity-cpsnark-v1"
        || st["n"] != 100000
        || st["query"].as_array().map(|a| a.len()) != Some(128)
        || st["query"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v.as_u64().map(|x| x > 255).unwrap_or(true))
        || st["radius"].as_u64().map(|x| x > 8_323_200).unwrap_or(true)
    {
        return Err("invalid statement".into());
    }
    let protocol = load_protocol(&st)?;
    let vk: legogro16::VerifyingKey<E> = read_canonical("distance.vk")?;
    if cmd == "verify" {
        let (ce, m, d) = deserialize(&fs::read(art().join("proof.bin"))?)?;
        let t = Instant::now();
        verify(&protocol, &st, &ce, &m, &vk, &d)?;
        let metrics = json!({"valid":true,"verifier_time_sec":t.elapsed().as_secs_f64(),"peak_ram_gib":rss()});
        write_json("verify.json", &metrics)?;
        println!("{metrics}");
        return Ok(());
    }
    let w = read_json("private_witness.json")?;
    let v = w["vector"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as u8)
        .collect::<Vec<_>>();
    let counter = w["counter"].as_u64().unwrap() as u32;
    let e = Integer::from_str_radix(w["prime"].as_str().unwrap(), 10)?;
    let q = query(&st);
    let radius = st["radius"].as_u64().unwrap();
    if cmd == "test" {
        for (vv, rr, expected) in [
            (v.clone(), distance(&v, &q), true),
            (v.clone(), distance(&v, &q) - 1, false),
            (q.clone(), 0, true),
        ] {
            let (_, cc) = prime(&vv);
            let cs = ConstraintSystem::<Fr>::new_ref();
            Circuit {
                v: Some(vv),
                counter: Some(cc),
                query: Some(q.clone()),
                radius: Some(rr),
            }
            .generate_constraints(cs.clone())?;
            assert_eq!(cs.is_satisfied()?, expected);
        }
        assert!(deserialize(b"bad").is_err());
        println!("representative/hash agreement and exact threshold cases passed");
        return Ok(());
    }
    if cmd != "bench" && cmd != "prove" {
        return Err("expected setup/prove/verify/bench/test".into());
    }
    let t = Instant::now();
    let pk: legogro16::ProvingKey<E> = read_canonical("distance.pk")?;
    let key_load_sec = t.elapsed().as_secs_f64();
    eprintln!(
        "Checked proving-key loading took {key_load_sec:.3}s (excluded from cached prover time)"
    );
    let mut samples = Vec::new();
    let mut previous = None;
    for i in 0..if cmd == "bench" { 6 } else { 1 } {
        let start = Instant::now();
        let mut r1 = rng_integer();
        let mut r2 = OsRng;
        let rho = Fr::rand(&mut r2);
        let r_q = bigint_to_integer::<P>(&rho);
        let ce = protocol
            .crs
            .crs_modeq
            .pedersen_commitment_parameters
            .commit(&e, &r_q)
            .map_err(|e| format!("{e:?}"))?;
        let tr = RefCell::new(Transcript::new(b"proximity-cpsnark-v1"));
        tr.borrow_mut()
            .append_message(b"statement", &context(&st, &ce));
        let mut channel = TranscriptVerifierChannel::new(&protocol.crs, &tr);
        protocol
            .prove(
                &mut channel,
                &mut r1,
                &mut r2,
                &Statement {
                    c_e_q: ce.clone(),
                    c_p: from_rsa(&st["accumulator"]),
                },
                &Witness {
                    e: e.clone(),
                    r_q,
                    w: from_rsa(&w["witness"]),
                },
            )
            .map_err(|e| format!("{e:?}"))?;
        let mem = channel.proof().map_err(|e| format!("{e:?}"))?;
        let mem_sec = start.elapsed().as_secs_f64();
        let t = Instant::now();
        let dist = legogro16::create_random_proof(
            Circuit {
                v: Some(v.clone()),
                counter: Some(counter),
                query: Some(q.clone()),
                radius: Some(radius),
            },
            Fr::rand(&mut r2),
            rho,
            &pk,
            &mut r2,
        )?;
        let dist_sec = t.elapsed().as_secs_f64();
        let total = start.elapsed().as_secs_f64();
        let t = Instant::now();
        verify(&protocol, &st, &ce, &mem, &vk, &dist)?;
        let verify_sec = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let bytes = serialize(&ce, &mem, &dist)?;
        let serialization = t.elapsed().as_secs_f64();
        let (ce2, m2, d2) = deserialize(&bytes)?;
        verify(&protocol, &st, &ce2, &m2, &vk, &d2)?;
        fs::write(art().join("proof.bin"), &bytes)?;
        // Rejection checks use independently altered expected statements and proof components.
        assert!(!linked_verify(&vk, &dist, &ce, &q, radius - 1));
        let mut altered_q = q.clone();
        altered_q[0] ^= 1;
        assert!(!linked_verify(&vk, &dist, &ce, &altered_q, radius));
        let mut bad = st.clone();
        bad["radius"] = json!(radius - 1);
        assert!(verify(&protocol, &bad, &ce, &mem, &vk, &dist).is_err());
        let mut bad = st.clone();
        bad["query"][0] = json!(q[0] ^ 1);
        assert!(verify(&protocol, &bad, &ce, &mem, &vk, &dist).is_err());
        let mut bad = st.clone();
        bad["accumulator"] = rsa_json(&G::op(
            &from_rsa(&st["accumulator"]),
            &G::unknown_order_elem(),
        ));
        assert!(verify(&protocol, &bad, &ce, &mem, &vk, &dist).is_err());
        if let Some(old) = previous.as_ref() {
            assert!(!linked_verify(&vk, old, &ce, &q, radius));
        }
        previous = Some(dist.clone());
        let m = json!({"run":i,"warmup":cmd=="bench"&&i==0,"membership_prover_sec":mem_sec,"distance_prover_sec":dist_sec,"prover_time_sec":total,"verifier_time_sec":verify_sec,"proof_size_bytes":bytes.len(),"serialization_sec":serialization,"peak_ram_gib":rss()});
        println!("{m}");
        samples.push(m);
    }
    write_json(
        "metrics.json",
        &json!({"method":"proximity_cpsnark","zero_knowledge":true,"rsa_bits":2048,"parameters":format!("{}",params()),"threads":rayon::current_num_threads(),"proving_key_load_sec":key_load_sec,"samples":samples}),
    )?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
