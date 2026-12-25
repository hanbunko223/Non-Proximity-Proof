use anyhow::{ensure, Result};
use halo2::halo2curves::{
    bn256::{Bn256, Fr as F, G1Affine as P, G2Affine as Q, G1, G2},
    ff::{BatchInvert, Field, PrimeField},
    group::{Curve, Group, GroupEncoding},
};
use rand_core::OsRng;
use rayon::prelude::*;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter, Read, Write},
    time::Instant,
};
mod circuit;
mod cq;
mod halo;
mod run;
mod setup;
mod trace;
fn pubpath(name: &str) -> String {
    format!("evidence/public/{name}")
}
const LOG_H: u32 = 15;
const H: usize = 1 << LOG_H;
const N: usize = 1_000_000;
const D: usize = 128;
const M: usize = 32;
const EF: usize = 128;
const K: usize = 100;
const TG: usize = 11;
const TB: usize = 130;
const ENTRY: usize = 118296;
const HEIGHT: usize = 4;
const INPUT: &str = "../../results/replication/atlas";
const WORK: &str = "private";
const SIZES: [usize; 3] = [1 << 20, 1 << 16, 1 << 20];
const WIDTH: [usize; 3] = [D + 1, 2 * M + 4, 2 * M + 1];
fn fr(x: usize) -> F {
    F::from(x as u64)
}
fn root(n: usize) -> F {
    assert!(n.is_power_of_two());
    F::ROOT_OF_UNITY.pow_vartime([1u64 << (F::S - n.trailing_zeros())])
}
fn path(s: &str) -> String {
    format!("{WORK}/{s}")
}
fn data(s: &str) -> Result<Vec<u8>> {
    Ok(fs::read(format!("{INPUT}/{s}.bin"))?)
}
fn u32s(b: &[u8]) -> Vec<usize> {
    b.chunks_exact(4)
        .map(|s| u32::from_le_bytes(s.try_into().unwrap()) as usize)
        .collect()
}
fn readp<R: Read>(r: &mut R) -> Result<P> {
    let mut a = <P as GroupEncoding>::Repr::default();
    r.read_exact(a.as_mut())?;
    Option::from(P::from_bytes(&a)).ok_or_else(|| anyhow::anyhow!("G1 encoding"))
}
fn readq<R: Read>(r: &mut R) -> Result<Q> {
    let mut a = <Q as GroupEncoding>::Repr::default();
    r.read_exact(a.as_mut())?;
    Option::from(Q::from_bytes(&a)).ok_or_else(|| anyhow::anyhow!("G2 encoding"))
}
fn readf<R: Read>(r: &mut R) -> Result<F> {
    let mut a = [0; 32];
    r.read_exact(&mut a)?;
    Option::from(F::from_repr(a)).ok_or_else(|| anyhow::anyhow!("Fr encoding"))
}
struct Graph {
    db: Vec<u8>,
    bottom: Vec<u32>,
    upper: Vec<u32>,
    pos: std::collections::HashMap<(usize, usize), usize>,
}
impl Graph {
    fn load() -> Result<Self> {
        let db = data("db")?;
        let b = data("graph")?;
        let a = u32s(&b[..12]);
        ensure!(a == [ENTRY, HEIGHT, 1032260] && b.len() == 12 + 264 * a[2] && db.len() == D * N);
        let mut bottom = vec![0u32; WIDTH[2]];
        let mut upper = vec![0u32; WIDTH[1]];
        let mut pos = std::collections::HashMap::new();
        for (i, s) in b[12..].chunks_exact(264).enumerate() {
            let v = u32s(s);
            let (l, id) = (v[0], v[1]);
            ensure!(id >= 1 && id <= N && l <= HEIGHT && v[2..].iter().all(|x| *x <= N));
            if i < N {
                ensure!(l == 0 && id == i + 1);
                bottom.extend(v[1..].iter().map(|x| *x as u32));
            } else {
                ensure!(l > 0);
                ensure!(pos.insert((id, l), upper.len() / WIDTH[1]).is_none());
                upper.extend([id as u32, l as u32]);
                for x in &v[2..2 + M] {
                    upper.extend([*x as u32, l as u32])
                }
                upper.extend([id as u32, (l - 1) as u32]);
                if l == 1 {
                    ensure!(pos.insert((id, 0), upper.len() / WIDTH[1]).is_none());
                    upper.extend([id as u32, 0]);
                    upper.resize(upper.len() + 2 * M, 0);
                    upper.extend([id as u32, 0]);
                }
            }
        }
        ensure!(upper.len() <= WIDTH[1] * SIZES[1]);
        Ok(Self {
            db,
            bottom,
            upper,
            pos,
        })
    }
    fn fill(&self, t: usize, i: usize, v: &mut [u32]) {
        if t == 0 {
            if i > 0 && i <= N {
                v[0] = i as u32;
                for (a, b) in v[1..].iter_mut().zip(&self.db[(i - 1) * D..i * D]) {
                    *a = *b as u32;
                }
            } else {
                v.fill(0)
            }
        } else {
            let a = if t == 1 { &self.upper } else { &self.bottom };
            let w = WIDTH[t];
            if i * w < a.len() {
                v.copy_from_slice(&a[i * w..(i + 1) * w])
            } else {
                v.fill(0)
            }
        }
    }
}
fn main() -> Result<()> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build_global()
        .unwrap();
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("setup") => setup::setup(),
        Some("replay") => trace::replay(),
        Some("keygen") => halo::keygen(),
        Some("smoke") => halo::smoke(),
        Some("prove") | Some("verify") | Some("negative") => {
            run::panel(&args[1], &args[2], &args[3..])
        }
        Some("detached") => run::detached(&args[2..]),
        Some("check") => circuit::check(args[2].parse()?),
        _ => anyhow::bail!("expected setup"),
    }
}

#[cfg(test)]
mod tests;
