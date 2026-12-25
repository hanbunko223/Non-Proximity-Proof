//! CCS Section 4. Fixed integer scales after setup. For the small-t experiment
//! exact checks, not an assumed concentration constant, protect the final proof.
use crate::index::*;
use rand::{RngExt, SeedableRng, rngs::StdRng};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::{Read, Write},
    path::Path,
};
pub const T: usize = 4;
pub const LEVELS: std::ops::RangeInclusive<usize> = 7..=9;
pub const SAMPLES: usize = 14132;
pub const SCALE: i64 = 65536;
pub const DEN: i128 = 1 << 50; // square of 512 * 2^16
pub const BYTES: usize = 528;
pub const HEAD: usize = 32 + BYTES;
type Hash = [u8; 32];
pub fn hash(parts: &[&[u8]]) -> Hash {
    let mut h = Sha256::new();
    for p in parts {
        h.update(p);
    }
    h.finalize().into()
}
pub fn parent(a: &Hash, b: &Hash) -> Hash {
    hash(&[b"amt/node", a, b])
}
pub fn tile_hash(mid: usize, data: &[u8]) -> Hash {
    hash(&[b"amt/tile", &(mid as u32).to_le_bytes(), data])
}
pub fn bytes(b: usize) -> usize {
    HEAD + T * b * BYTES
}
pub fn count(l: usize) -> usize {
    N >> l
}
pub fn tile_id(a: usize, l: usize) -> usize {
    (7..l).map(count).sum::<usize>() + (a >> l)
}
pub fn offset(a: usize, l: usize) -> usize {
    (7..l).map(|k| count(k) * bytes(1 << k)).sum::<usize>() + (a >> l) * bytes(1 << l)
}
pub fn extent() -> usize {
    offset(0, 10)
}
#[derive(Default)]
pub struct Sampler {
    pub diag: Vec<Vec<i64>>,
    pub file: Vec<u8>,
    pub root: Hash,
}
fn normal(rng: &mut StdRng) -> i64 {
    let r = (-2.0 * (1.0 - rng.random::<f64>()).ln()).sqrt();
    let f = r * (std::f64::consts::TAU * rng.random::<f64>()).cos();
    (f.clamp(-13., 13.) * SCALE as f64).round() as i64
}
pub fn hadamard<const D: usize>(z: &mut [[i64; D]]) {
    assert!(z.len().is_power_of_two());
    let mut half = 1;
    while half < z.len() {
        for block in z.chunks_exact_mut(2 * half) {
            let (a, b) = block.split_at_mut(half);
            for (x, y) in a.iter_mut().zip(b) {
                for j in 0..D {
                    let v = x[j];
                    x[j] = v + y[j];
                    y[j] = v - y[j];
                }
            }
        }
        half *= 2;
    }
}
fn encode(v: &[i64; 130], dst: &mut [u8]) {
    assert_eq!(dst.len(), BYTES);
    for (i, &n) in v[..128].iter().enumerate() {
        dst[4 * i..4 * i + 4].copy_from_slice(&i32::try_from(n).unwrap().to_le_bytes());
    }
    dst[512..520].copy_from_slice(&v[128].to_le_bytes());
    dst[520..528].copy_from_slice(&v[129].to_le_bytes());
}
pub fn dot(row: &[u8], q: &[i32; 128], bias: i64) -> (i64, i64) {
    assert_eq!(row.len(), BYTES);
    let mut v = i64::from_le_bytes(row[512..520].try_into().unwrap());
    let constant = i64::from_le_bytes(row[520..528].try_into().unwrap());
    for j in 0..128 {
        v += q[j] as i64 * i32::from_le_bytes(row[4 * j..4 * j + 4].try_into().unwrap()) as i64;
    }
    (v + bias * constant, constant)
}
fn tile(x: &[u8], d: &[i64], dest: &mut [u8]) {
    let n = x.len() / 128;
    let mut p = vec![[0i64; 130]; n];
    let mut s = [0; 130];
    for (r, y) in x.chunks_exact(128).zip(p.iter_mut()) {
        for j in 0..128 {
            y[j] = r[j] as i64 - 128;
            y[128] += y[j] * y[j];
        }
        y[129] = 1;
        for j in 0..130 {
            s[j] += y[j];
        }
    }
    encode(&s, &mut dest[32..HEAD]);
    let mut z = p.clone();
    for (k, weights) in d.chunks_exact(n).enumerate() {
        for ((a, y), &w) in z.iter_mut().zip(&p).zip(weights) {
            for j in 0..130 {
                a[j] = w * y[j];
            }
        }
        hadamard(&mut z);
        for (i, v) in z.iter().enumerate() {
            let off = HEAD + (k * n + i) * BYTES;
            encode(v, &mut dest[off..off + BYTES]);
        }
    }
}
pub fn setup(idx: &Index, dir: &Path) -> Hash {
    let mut seed = [0; 32];
    fs::File::open("/dev/urandom")
        .unwrap()
        .read_exact(&mut seed)
        .unwrap();
    let mut rng = StdRng::from_seed(seed);
    let mut diag = vec![vec![]; 10];
    let mut file = fs::File::create_new(dir.join("projections.bin")).unwrap();
    let leaves = tile_id(0, 10).next_power_of_two();
    let mut tree = vec![[0; 32]; 2 * leaves];
    for l in LEVELS {
        let b = 1 << l;
        diag[l] = (0..b * T).map(|_| normal(&mut rng)).collect();
        let mut chunk = vec![0u8; bytes(b) * 128];
        for j in (0..count(l)).step_by(128) {
            let n = (count(l) - j).min(128);
            let buf = &mut chunk[..n * bytes(b)];
            for v in buf.chunks_exact_mut(bytes(b)) {
                v[..32].copy_from_slice(&rng.random::<Hash>());
            }
            let id = tile_id(j * b, l);
            tree[leaves + id..][..n]
                .par_iter_mut()
                .zip(buf.par_chunks_mut(bytes(b)))
                .enumerate()
                .for_each(|(i, (h, dst))| {
                    let a = (i + j) * b;
                    tile(&idx.ordered[128 * a..][..128 * b], &diag[l], dst);
                    *h = tile_hash(a + b / 2, dst);
                });
            file.write_all(buf).unwrap();
        }
        eprintln!("Stored transforms of {} x {b} blocks", count(l));
    }
    assert_eq!(file.metadata().unwrap().len(), extent() as u64);
    file.sync_all().unwrap();
    for i in (1..leaves).rev() {
        tree[i] = parent(&tree[2 * i], &tree[2 * i + 1]);
    }
    fs::write(dir.join("tree.bin"), tree.as_flattened()).unwrap();
    fs::write(dir.join("diags.bin"), bincode::serialize(&diag).unwrap()).unwrap();
    tree[1]
}
impl Sampler {
    pub fn load(dir: &Path, stored: bool) -> Self {
        let diag: Vec<Vec<i64>> =
            bincode::deserialize(&fs::read(dir.join("diags.bin")).unwrap()).unwrap();
        let mut buf = [0; 64];
        fs::File::open(dir.join("tree.bin"))
            .unwrap()
            .read_exact(&mut buf)
            .unwrap();
        let root = buf[32..].try_into().unwrap();
        let file = if stored {
            let f = fs::read(dir.join("projections.bin")).unwrap();
            assert_eq!(f.len(), extent());
            let leaves = tile_id(0, 10).next_power_of_two();
            let mut tree = vec![[0; 32]; 2 * leaves];
            for l in LEVELS {
                let len = bytes(1 << l);
                let base = leaves + tile_id(0, l);
                tree[base..base + count(l)]
                    .par_iter_mut()
                    .enumerate()
                    .for_each(|(j, x)| {
                        let a = j << l;
                        *x = tile_hash(a + (1 << (l - 1)), &f[offset(a, l)..][..len]);
                    });
            }
            for i in (1..leaves).rev() {
                tree[i] = parent(&tree[2 * i], &tree[2 * i + 1]);
            }
            assert_eq!(tree[1], root);
            f
        } else {
            vec![]
        };
        Self { diag, file, root }
    }
    pub fn block(&self, a: usize, l: usize) -> &[u8] {
        &self.file[offset(a, l)..][..bytes(1 << l)]
    }
}
pub struct Draw {
    pub mult: Vec<Vec<u16>>,
}
impl Draw {
    pub fn new(root: &Hash, q: &[u8], cut: u32, ids: &[u32]) -> Self {
        let seed = hash(&[
            b"amt/draw-v1",
            root,
            q,
            &cut.to_le_bytes(),
            &bincode::serialize(ids).unwrap(),
        ]);
        let mut tape = StdRng::from_seed(seed);
        let mut mult = vec![vec![]; 10];
        for l in LEVELS {
            mult[l] = vec![0; T << l];
            let mask = (T << l) - 1;
            for _ in 0..SAMPLES {
                mult[l][tape.random::<u32>() as usize & mask] += 1;
            }
        }
        Self { mult }
    }
}
// Exact weighted order statistic. Multiplicity is essential when sampling
// the same transform row more than once.
pub fn quantile(z: &mut [(u64, u16)]) -> u64 {
    let mut rank = 3 * SAMPLES / 4;
    let mut a = z;
    loop {
        let k = a.len() / 2;
        let (left, pivot, right) = a.select_nth_unstable_by_key(k, |x| x.0);
        let count = left.iter().map(|x| x.1 as usize).sum::<usize>();
        if count >= rank {
            a = left;
            continue;
        }
        rank -= count;
        if rank <= pivot.1 as usize {
            return pivot.0;
        }
        rank -= pivot.1 as usize;
        a = right;
    }
}
pub fn project(
    data: &[u8],
    q: &[i32; 128],
    bias: i64,
    l: usize,
    draw: &Draw,
    work: &mut [(u64, u16)],
) -> (i64, u64) {
    let b = 1i64 << l;
    let (u, n) = dot(&data[32..HEAD], q, bias);
    assert_eq!(n, b);
    let buf = &mut work[..T << l];
    for ((v, row), &m) in buf
        .iter_mut()
        .zip(data[HEAD..].chunks_exact(BYTES))
        .zip(&draw.mult[l])
    {
        let (x, w) = dot(row, q, bias);
        *v = ((b * x - w * u).unsigned_abs(), m);
    }
    (u, quantile(buf))
}
pub fn factor(g: &[i64], u: i64, d: &[i64], l: usize, draw: &Draw, work: &mut [(u64, u16)]) -> u64 {
    let n = g.len();
    let mut tmp = [[0i64; 1]; 512];
    for ((ds, buf), _) in d.chunks_exact(n).zip(work.chunks_exact_mut(n)).zip(0..T) {
        for ((x, &w), &gap) in tmp.iter_mut().zip(ds).zip(g) {
            x[0] = w * (gap * n as i64 - u);
        }
        hadamard(&mut tmp[..n]);
        for (x, y) in tmp.iter().zip(buf) {
            y.0 = x[0].unsigned_abs();
        }
    }
    let buf = &mut work[..T * n];
    for (v, &m) in buf.iter_mut().zip(&draw.mult[l]) {
        v.1 = m;
    }
    quantile(buf)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn projected_order_statistic() {
        let mut rng = StdRng::from_seed([5; 32]);
        assert_eq!(
            ((200. * ((4. * N as f64).ln() + 80. * std::f64::consts::LN_2) / 4.).ceil() as usize)
                * 4,
            SAMPLES
        );
        for l in LEVELS {
            let b = 1 << l;
            let mut x = vec![0u8; 128 * b];
            rng.fill(x.as_mut_slice());
            let q = [57u8; 128];
            let neg = std::array::from_fn(|j| -2 * (q[j] as i32 - 128));
            let g: Vec<i64> = x
                .chunks_exact(128)
                .map(|r| r.iter().map(|&v| (v as i64 - 57).pow(2)).sum::<i64>() - 47)
                .collect();
            let u = g.iter().sum::<i64>();
            let diag: Vec<_> = (0..T * b).map(|_| normal(&mut rng)).collect();
            let mut dst = vec![0; bytes(b)];
            tile(&x, &diag, &mut dst);
            let draw = Draw::new(&[0; 32], &q, 47, &[5, 10]);
            let mut w = vec![(0, 0); b * T];
            let (a, c) = project(&dst, &neg, 128 * 71 * 71 - 47, l, &draw, &mut w);
            assert_eq!(a, u);
            let mut direct = vec![];
            for &(v, n) in &w {
                direct.extend(std::iter::repeat_n(v, n as usize));
            }
            direct.sort_unstable();
            assert_eq!(c, direct[3 * SAMPLES / 4 - 1]);
            assert_eq!(factor(&g, u, &diag, l, &draw, &mut w), c);
            assert_eq!(
                factor(&vec![7; b], 7 * b as i64, &diag, l, &draw, &mut w),
                0
            );
        }
    }
}
