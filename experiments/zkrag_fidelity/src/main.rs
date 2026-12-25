// Standalone zkRAG retrieval experiment. All online commands take a pinned
// verifier directory. Only the offline generator creates table material.
use curves::{
    bn256::{multi_miller_loop, Fr as F, G1Affine as P, G2Affine as Q, G2Prepared, Gt, G1, G2},
    ff::{BatchInvert, Field, FromUniformBytes, PrimeField},
    group::{Curve, Group, GroupEncoding},
    msm::msm_best,
    pairing::MillerLoopResult,
    serde::SerdeObject,
};
use rand_core::{OsRng, SeedableRng};
use rayon::prelude::*;
use serde_json::json;
use sha2::{Digest, Sha256, Sha512};
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter, Read, Write},
    time::Instant,
};

mod protocol;
mod queue;
mod search;
mod setup;
mod traversal;
use protocol::Statement;
mod lookup;
mod pcs;
mod sum;
const N: usize = 1 << 20;
const DB: usize = 1_000_000;
const D: usize = 128;
const WIDTH: [usize; 2] = [129, 66];
const START: [usize; 2] = [2, 131];
const STRIDE: usize = 197;
const MAX: usize = 17;
const MASK: usize = 32;
const DEG: usize = 4 * (MASK + 1) + 4;
const INF: usize = 1 << 23;
const PANEL: [usize; 10] = [6194, 5624, 3762, 2129, 6438, 7729, 2628, 8319, 9636, 4838];
fn f(n: usize) -> F {
    F::from(n as u64)
}
fn int(x: F) -> usize {
    u64::from_le_bytes(x.to_repr()[..8].try_into().unwrap()) as usize
}
fn log(n: usize) -> usize {
    n.max(4).next_power_of_two().trailing_zeros() as usize
}
fn powers(x: F, n: usize) -> Vec<F> {
    let mut t = F::ONE;
    (0..n)
        .map(|_| {
            let v = t;
            t *= x;
            v
        })
        .collect()
}
fn ms(a: &[F], b: &[P]) -> G1 {
    assert_eq!(a.len(), b.len());
    msm_best(a, b)
}
fn gm(x: F) -> G1 {
    G1::generator() * x
}
fn fsbytes(p: &str) -> Vec<u8> {
    fs::read(p).unwrap_or_else(|e| panic!("{p}: {e}"))
}
fn hash(b: &[u8]) -> String {
    hex::encode(Sha256::digest(b))
}
fn readp(r: &mut impl Read) -> P {
    let mut a = <P as GroupEncoding>::Repr::default();
    r.read_exact(a.as_mut()).unwrap();
    Option::<P>::from(P::from_bytes(&a)).expect("G1 encoding")
}
fn readq(r: &mut impl Read) -> Q {
    let mut a = <Q as GroupEncoding>::Repr::default();
    r.read_exact(a.as_mut()).unwrap();
    Option::<Q>::from(Q::from_bytes(&a)).expect("G2 encoding")
}
fn readf(r: &mut impl Read) -> F {
    let mut a = [0; 32];
    r.read_exact(&mut a).unwrap();
    Option::<F>::from(F::from_repr(a)).expect("field encoding")
}
fn verify_pair(v: &[(G1, Q)]) {
    let a: Vec<_> = v
        .iter()
        .map(|(x, y)| (x.to_affine(), G2Prepared::from(*y)))
        .collect();
    assert!(
        multi_miller_loop(&a.iter().map(|(x, y)| (x, y)).collect::<Vec<_>>())
            .final_exponentiation()
            == Gt::identity(),
        "pairing"
    )
}
fn eqv(r: &[F]) -> Vec<F> {
    let mut a = vec![F::ONE];
    for &x in r {
        let m = a.len();
        a.resize(2 * m, F::ZERO);
        for i in 0..m {
            let y = a[i] * x;
            a[i + m] = y;
            a[i] -= y;
        }
    }
    a
}
fn ints(data: &[u8]) -> Vec<u32> {
    data.chunks_exact(4)
        .map(|a| u32::from_le_bytes(a.try_into().unwrap()))
        .collect()
}
struct Graph {
    data: Vec<u8>,
    edges: Vec<u32>,
    entry: usize,
    height: usize,
    rows: usize,
    upper: std::collections::HashMap<(usize, usize), usize>,
}
impl Graph {
    fn load() -> Self {
        let cfg: serde_json::Value =
            serde_json::from_slice(&fsbytes("../../results/rag/graph.json")).unwrap();
        let load = |file: &str| {
            let v = fsbytes(&format!("../../results/rag/{file}"));
            assert_eq!(hash(&v), cfg["sha256"][file].as_str().unwrap());
            v
        };
        let data = load("db.bin");
        assert_eq!(data.len(), DB * D);
        let e = load("graph.bin");
        let a = ints(&e[..12]);
        let (entry, height, rows) = (a[0] as usize, a[1] as usize, a[2] as usize);
        let edges = ints(&e[12..]);
        assert_eq!(edges.len(), rows * 66);
        assert!(rows < N);
        let mut upper = std::collections::HashMap::new();
        for (i, row) in edges.chunks_exact(66).enumerate() {
            if i < DB {
                assert_eq!((row[0], row[1]), (0, (i + 1) as u32));
            } else {
                assert!(row[0] > 0 && row[34..].iter().all(|&x| x == 0));
                assert!(upper
                    .insert((row[0] as usize, row[1] as usize), i + 1)
                    .is_none());
            }
            assert!(row[1..].iter().all(|&id| id as usize <= DB));
        }
        Self {
            data,
            edges,
            entry,
            height,
            rows,
            upper,
        }
    }
    fn edge(&self, id: usize) -> &[u32] {
        &self.edges[(id - 1) * 66..id * 66]
    }
    fn point(&self, id: usize) -> &[u8] {
        &self.data[(id - 1) * D..id * D]
    }
    fn col(&self, i: usize, j: usize) -> usize {
        if i == 0 {
            0
        } else if j < 129 {
            if i > DB {
                0
            } else if j == 0 {
                i
            } else {
                self.point(i)[j - 1] as usize
            }
        } else if i > self.rows {
            0
        } else {
            self.edge(i)[j - 129] as usize
        }
    }
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    match a[1].as_str() {
        "verify" | "prove" => protocol::panel(&a),
        "setup" => setup::generate(),
        "accuracy" => search::accuracy(),
        "diagnostic" => gadget_check(a[2].parse().unwrap()),
        _ => panic!("unknown command"),
    }
}
fn gadget_check(n: usize) {
    let k = pcs::Keys::load("evidence", true);
    let g = Graph::load();
    let check = |s: &mut pcs::Session| {
        let v = s.hint(n, |_, i| f(i % 64));
        s.range(v, 12);
        let y = s.section(v, 0, 7);
        s.value(y, 5, f(5));
        let rows = (0..n).map(|i| i * 29 + 1).collect::<Vec<_>>();
        let cols: Vec<_> = (0..129)
            .map(|j| s.hint(n, |_, i| f(g.col(rows[i], j))))
            .collect();
        s.hybrid(0, &cols, &rows, n);
        s.mark("end");
    };
    let mut s = pcs::Session::new(&k, b"diagnostic", None);
    let now = Instant::now();
    check(&mut s);
    println!(
        "prove {} {:?} {}",
        now.elapsed().as_secs_f64(),
        s.stats,
        s.pos
    );
    let now = Instant::now();
    let mut r = pcs::Session::new(&k, b"diagnostic", Some(s.proof));
    check(&mut r);
    assert_eq!(r.pos, r.proof.len());
    println!("verify {} {:?}", now.elapsed().as_secs_f64(), r.stats);
}
