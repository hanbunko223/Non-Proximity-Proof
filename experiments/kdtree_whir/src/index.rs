//! Original variance-median tree in unsigned SIFT coordinates. Subtracting
//! 128 everywhere leaves the split order, variance and distances unchanged.
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
pub const N: usize = 1_000_000;
pub const DIMS: usize = 128;
pub const LEAVES: usize = 1 << 18;
pub const POINT: usize = 2 * LEAVES;
pub const SITES: usize = POINT + N;
pub const WIDTH: usize = 4096;
pub const BOX_BLOCKS: usize = POINT / WIDTH;
pub const ROWS: usize = SITES.div_ceil(WIDTH);
pub const COLS: usize = 128 * 256;
pub const BOX_COLS: usize = BOX_BLOCKS * COLS;
pub const KEY_LEN: usize = BOX_COLS + (ROWS - BOX_BLOCKS) * 129;
pub const RAW: &str = "c05e675d849854591c6d8eafbc77a0a061cf49f708ba8b9d87aa3f459e4a31a6";
pub const DOMAIN: &[u8] = b"sift1m/kd-variance-median-b4/box-digits-v1/6x26";
pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|x| format!("{:02x}", x)).collect()
}
pub fn original() -> Vec<u8> {
    let db = fs::read("../../private_registration/rows/original.bin").unwrap();
    assert_eq!(db.len(), N * DIMS);
    assert_eq!(hex(&Sha256::digest(&db)), RAW);
    db
}
pub struct Index {
    pub order: Vec<u32>,
    pub pos: Vec<u32>,
    pub boxes: Vec<[u8; 256]>,
    pub ordered: Vec<u8>,
}
fn split(ids: &mut [u32], db: &[u8]) {
    if ids.len() <= 4 {
        ids.sort_unstable();
        return;
    }
    let mut s = [0u32; 128];
    let mut sq = s;
    // Avoid overflow in the sums of squares by accumulating in blocks.
    let mut total = [0u64; 128];
    for chunk in ids.chunks(32768) {
        sq.fill(0);
        for &id in chunk {
            let i = id as usize * 128;
            let row = &db[i..i + 128];
            for j in 0..128 {
                let x = row[j] as u32;
                s[j] += x;
                sq[j] += x * x;
            }
        }
        for j in 0..128 {
            total[j] += sq[j] as u64
        }
    }
    let len = ids.len();
    let axis = (0..128)
        .max_by_key(|&j| {
            (
                total[j] * len as u64 - (s[j] as u64).pow(2),
                std::cmp::Reverse(j),
            )
        })
        .unwrap();
    ids.select_nth_unstable_by_key(len / 2, |&id| (db[id as usize * 128 + axis], id));
    let (l, r) = ids.split_at_mut(len / 2);
    if len >= 8192 {
        rayon::join(|| split(l, db), || split(r, db));
    } else {
        split(l, db);
        split(r, db)
    }
}
// All leaf boundaries follow from the public N and median splits.
pub fn cuts() -> Vec<usize> {
    fn walk(a: usize, b: usize, v: &mut Vec<usize>) {
        if b - a <= 4 {
            v.push(a)
        } else {
            let c = (a + b) / 2;
            walk(a, c, v);
            walk(c, b, v)
        }
    }
    let mut v = Vec::with_capacity(LEAVES + 1);
    walk(0, N, &mut v);
    v.push(N);
    assert_eq!(v.len(), LEAVES + 1);
    v
}
impl Index {
    pub fn build(db: &[u8]) -> Self {
        let mut order: Vec<_> = (0..N as u32).collect();
        split(&mut order, db);
        let mut pos = vec![u32::MAX; N];
        let mut ordered = Vec::with_capacity(128 * N);
        for (i, &id) in order.iter().enumerate() {
            let id = id as usize;
            assert_eq!(pos[id], u32::MAX);
            pos[id] = i as u32;
            ordered.extend_from_slice(&db[id * 128..][..128])
        }
        let ends = cuts();
        let mut boxes = vec![[0u8; 256]; POINT];
        boxes[LEAVES..]
            .par_iter_mut()
            .enumerate()
            .for_each(|(l, b)| {
                b[..128].fill(255);
                for row in ordered[128 * ends[l]..128 * ends[l + 1]].chunks_exact(128) {
                    for j in 0..128 {
                        b[j] = b[j].min(row[j]);
                        b[128 + j] = b[128 + j].max(row[j]);
                    }
                }
            });
        for depth in (0..18).rev() {
            let n = 1 << depth;
            let (a, b) = boxes.split_at_mut(2 * n);
            a[n..]
                .par_iter_mut()
                .zip(b.par_chunks_exact(2))
                .for_each(|(p, c)| {
                    for j in 0..128 {
                        p[j] = c[0][j].min(c[1][j]);
                        p[j + 128] = c[0][j + 128].max(c[1][j + 128]);
                    }
                });
        }
        Self {
            order,
            pos,
            boxes,
            ordered,
        }
    }
    pub fn audit(&self, db: &[u8]) {
        let ends = cuts();
        for (i, &id) in self.order.iter().enumerate() {
            assert_eq!(self.pos[id as usize] as usize, i);
            assert_eq!(
                &db[id as usize * 128..][..128],
                &self.ordered[128 * i..][..128]
            )
        }
        for p in 1..POINT {
            let (l, r) = if p >= LEAVES {
                (ends[p - LEAVES], ends[p - LEAVES + 1])
            } else {
                (2 * p, 2 * p + 2)
            };
            let mut lo = [255; 128];
            let mut hi = [0; 128];
            for i in l..r {
                let (u, v) = if p >= LEAVES {
                    let row = &self.ordered[i * 128..][..128];
                    (row, row)
                } else {
                    self.boxes[i].split_at(128)
                };
                for d in 0..128 {
                    lo[d] = lo[d].min(u[d]);
                    hi[d] = hi[d].max(v[d]);
                }
            }
            assert_eq!(lo, self.boxes[p][..128]);
            assert_eq!(hi, self.boxes[p][128..]);
        }
    }
    pub fn save(&self, dir: &Path) {
        let mut f = Vec::with_capacity(4 * N + 256 * POINT);
        for &i in &self.order {
            f.extend(i.to_le_bytes());
        }
        f.extend_from_slice(self.boxes.as_flattened());
        fs::write(dir.join("index.bin"), f).unwrap();
    }
    pub fn read(dir: &Path, db: &[u8]) -> Self {
        let f = fs::read(dir.join("index.bin")).unwrap();
        assert_eq!(f.len(), 4 * N + 256 * POINT);
        let order: Vec<u32> = f[..4 * N]
            .chunks_exact(4)
            .map(|a| u32::from_le_bytes(a.try_into().unwrap()))
            .collect();
        let mut pos = vec![u32::MAX; N];
        let mut ordered = Vec::with_capacity(128 * N);
        for (i, &id) in order.iter().enumerate() {
            let j = id as usize;
            assert_eq!(pos[j], u32::MAX);
            pos[j] = i as u32;
            ordered.extend_from_slice(&db[128 * j..][..128])
        }
        let boxes = f[4 * N..]
            .chunks_exact(256)
            .map(|b| b.try_into().unwrap())
            .collect();
        Self {
            order,
            pos,
            boxes,
            ordered,
        }
    }
}
