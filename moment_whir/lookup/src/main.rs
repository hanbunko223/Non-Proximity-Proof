use p3_challenger::{
    CanObserve, CanSample, CanSampleBits, FieldChallenger, HashChallenger, SerializingChallenger64,
};
use p3_commit::Mmcs;
use p3_dft::{Radix2DFTSmallBatch, TwoAdicSubgroupDft};
use p3_field::{
    BasedVectorSpace, PrimeCharacteristicRing, PrimeField64,
    extension::CubicTrinomialExtensionField,
};
use p3_goldilocks::Goldilocks as F;
use p3_merkle_tree::MerkleTreeMmcs;
use p3_multilinear_util::poly::Poly;
use p3_symmetric::{CryptographicHasher, PseudoCompressionFunction};
use p3_whir::{
    parameters::{FoldingFactor, ProtocolParameters, SecurityAssumption},
    pcs::zk::*,
};
use rand::{RngExt, SeedableRng, rngs::StdRng};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
    time::Instant,
};

type E = CubicTrinomialExtensionField<F>;
type D = [u8; 32];
type Ch = SerializingChallenger64<F, HashChallenger<u8, Sha, 32>>;
type M = MerkleTreeMmcs<F, u8, Sha, Sha, 2, 32>;
type Cap = <M as Mmcs<F>>::Commitment;
type Opening = ZkWhirRelationProof<F, E, M>;
type Cfg = ZkWhirConfig<E, F, Ch>;
type Dft = Radix2DFTSmallBatch<F>;
const N: usize = 1_000_000;
const K: usize = 32768;

const W: usize = 1 << 20;
const PUB: usize = 13396;
const RESERVE: usize = 2;
const DOMAIN: &[u8] =
    b"sift1m/means100/sha256/goldilocks-cubic/reuse-v1/23-22/j136/l4/r2/m2/224/768/art5x32";
fn hash(tag: u8, parts: &[&[u8]]) -> D {
    let mut h = Sha256::new();
    h.update([tag]);
    for p in parts {
        h.update(p);
    }
    h.finalize().into()
}
#[derive(Clone, Copy, Debug)]
struct Sha;
impl CryptographicHasher<u8, D> for Sha {
    fn hash_iter<I: IntoIterator<Item = u8>>(&self, input: I) -> D {
        let bytes: Vec<_> = input.into_iter().collect();
        hash(10, &[&bytes])
    }
}
impl CryptographicHasher<F, D> for Sha {
    fn hash_iter<I: IntoIterator<Item = F>>(&self, input: I) -> D {
        let mut h = Sha256::new();
        h.update([11]);
        for v in input {
            h.update(v.as_canonical_u64().to_le_bytes());
        }
        h.finalize().into()
    }
}
impl PseudoCompressionFunction<D, 2> for Sha {
    fn compress(&self, x: [D; 2]) -> D {
        hash(12, &[&x[0], &x[1]])
    }
}
const PROFILE: &str = "6442-2-6-468/lookup-21/ranges-v4-120";
fn cfg(log: usize) -> Cfg {
    assert_eq!(log, 21);
    let v: Vec<_> = PROFILE.split('/').next().unwrap().split('-').collect();
    let digits = |s: &str| s.bytes().map(|x| (x - b'0') as usize).collect::<Vec<_>>();
    let f = digits(v[0]);
    let rate: usize = v[1].parse().unwrap();
    let mask_rate: usize = v[2].parse().unwrap();
    let rates = if v[3] == "auto" { vec![] } else { digits(v[3]) };

    let mut c = Cfg::new(
        log,
        ProtocolParameters {
            security_level: 136,
            pow_bits: 12,
            round_log_inv_rates: rates,
            folding_factor: FoldingFactor::PerRound(f),
            soundness_type: SecurityAssumption::JohnsonBound,
            starting_log_inv_rate: rate,
        },
        ZkParameters {
            ell_zk: 4,
            mask_log_inv_rate: mask_rate,
        },
    )
    .unwrap();
    // Reserve at least 136 bits of spot-check exponent even counting
    // masking coefficients and before PoW. 1.05 is the library's Johnson
    // safety factor. Geometry and counts are fixed by the verifier build.
    {
        let counts = [148usize, 72, 52];
        assert_eq!(c.inner.n_rounds(), counts.len());
        for (i, count) in counts.into_iter().enumerate() {
            let p = &mut c.inner.round_parameters[i];
            let height = p.domain_size >> p.folding_factor;
            let words = (1usize << p.num_variables) + count + RESERVE;
            let jb = 1.05 * (words as f64 / height as f64).sqrt();
            assert!(-jb.log2() * (count as f64) >= 136.0);
            assert!(count >= p.num_queries);
            p.num_queries = count;
            c.oracle_randomness[i] = count;
            c.switch_masks[i] =
                MaskCodeShape::new(count + p.ood_samples, c.mask_queries, mask_rate);
        }
    }
    // The terminal RS dimension must include the blinding coefficients.
    // See the terminal-budget derivation in ethereum/spartan-whir.
    let f = c.inner.final_round_config();
    let size = f.domain_size >> f.folding_factor;
    let mut count = c.inner.final_queries;
    let mode = SecurityAssumption::JohnsonBound;
    loop {
        let dim = ((1usize << f.num_variables) + count + RESERVE).next_power_of_two();
        assert!(dim < size);
        let rate = (size / dim).ilog2() as usize;
        let required = mode.queries(136, rate);
        if required <= count {
            break;
        }
        count = required;
    }
    c.inner.final_queries = count;
    c.inner.final_pow_bits = 0;
    *c.oracle_randomness.last_mut().unwrap() = count;
    {
        // The number of spots and the number of random coefficients serve
        // different purposes. Never consume the two extra rows as queries.
        for t in &mut c.oracle_randomness {
            *t += RESERVE;
        }
        let masks = c.mask_queries + RESERVE;
        c.sumcheck_mask = MaskCodeShape::new(c.zk.ell_zk, masks, mask_rate);
        for i in 0..c.inner.n_rounds() {
            let ood = c.inner.round_parameters[i].ood_samples;
            c.switch_masks[i] = MaskCodeShape::new(c.oracle_randomness[i] + ood, masks, mask_rate);
        }
    }
    assert!(c.inner.check_pow_bits());
    c.with_fresh_mask_batching(FreshMaskBatching::SameHeight)
        .with_sumcheck_mask_packing(true)
        .unwrap()
}
fn sample(ch: &mut Ch) -> E {
    ch.sample()
}
fn send(ch: &mut Ch, x: E) {
    ch.observe_algebra_element(x);
}
fn read_e(a: &[F]) -> E {
    E::from_basis_coefficients_slice(&a[..3]).unwrap()
}
fn relation(v: Vec<E>, target: E) -> CommittedRelation<E> {
    let mut r = CommittedRelation::empty();
    r.target = target;
    r.source.constraints.push(SourceConstraint {
        term: SourceTerm::Dense(v),
        coeff: E::ONE,
    });
    r
}
fn fresh() -> StdRng {
    let mut s = [0; 32];
    fs::File::open("/dev/urandom")
        .unwrap()
        .read_exact(&mut s)
        .unwrap();
    StdRng::from_seed(s)
}
fn digits(v: &E) -> &[F] {
    v.as_basis_coefficients_slice()
}
mod artemis;
#[allow(dead_code)]
#[path = "../../src/database.rs"]
mod database;
mod gates;
mod linear;
mod moment;
mod protocol;
mod seed;
fn bind_bytes(ch: &mut Ch, tag: u8, v: &[u8]) {
    for x in hash(tag, &[v]) {
        ch.observe(F::new(x as u64));
    }
}
fn decode<T: serde::de::DeserializeOwned + Serialize>(v: &[u8]) -> T {
    use bincode::Options;
    let t: T = bincode::DefaultOptions::new()
        .with_fixint_encoding()
        .with_limit(v.len() as u64)
        .reject_trailing_bytes()
        .deserialize(v)
        .unwrap();
    assert_eq!(bincode::serialize(&t).unwrap(), v);
    t
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    match a[1].as_str() {
        "enroll" => artemis::enroll(Path::new(&a[2]), Path::new(&a[3])),
        "geometry" => protocol::geometry(),
        "service" => protocol::service(&a),
        "resident" => protocol::resident(&a),

        "verify" | "verify-expected" => {
            std::panic::set_hook(Box::new(|_| {}));
            let ok = std::panic::catch_unwind(|| protocol::check(&a)).is_ok();
            println!("{}", json!({"accepted":ok}));
            if !ok {
                std::process::exit(1)
            }
        }
        _ => panic!("unknown operation"),
    }
}
