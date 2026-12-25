//! A complete dyadic block is addressed by its midpoint. Its length equals
//! twice the least significant set bit of the midpoint. Never extend into padding.
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
pub const N: usize = 1_000_000;
pub const POINT: usize = 1 << 20;
pub const SITES: usize = POINT + N;
pub const WIDTH: usize = 4096;
pub const BOX_BLOCKS: usize = POINT / WIDTH;
pub const ROWS: usize = SITES.div_ceil(WIDTH);
pub const COLS: usize = 128 * 256;
pub const BOX_COLS: usize = BOX_BLOCKS * COLS;
pub const KEY_LEN: usize = BOX_COLS + (ROWS - BOX_BLOCKS) * 129;
pub const DOMAIN: &[u8] = b"sift1m/moment-tree/t4-cut64-s14132-delta48/box-mid-v1";
pub const LIMIT: usize = 1023;
pub const RAW: &str = "c05e675d849854591c6d8eafbc77a0a061cf49f708ba8b9d87aa3f459e4a31a6";
pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}
pub fn original() -> Vec<u8> {
    let db = fs::read("../../private_registration/rows/original.bin").unwrap();
    assert_eq!(db.len(), N * 128);
    assert_eq!(hex(&Sha256::digest(&db)), RAW);
    db
}
pub fn lowbit(i: usize) -> usize {
    i & i.wrapping_neg()
}
pub fn decompose(mut a: usize, b: usize, mut visit: impl FnMut(usize, usize)) {
    assert!(a < b && b <= N);
    while a < b {
        let n = 1usize << a.trailing_zeros().min((b - a).ilog2());
        visit(a, n);
        a += n
    }
}
#[inline(always)]
pub fn merge(r: &mut [u8; 256], b: &[u8; 256]) {
    for i in 0..128 {
        r[i] = r[i].min(b[i]);
        r[i + 128] = r[i + 128].max(b[i + 128]);
    }
}
pub struct Index {
    pub order: Vec<u32>,
    pub ordered: Vec<u8>,
    pub boxes: Vec<[u8; 256]>,
    pub sampler: super::transform::Sampler,
}
impl Index {
    fn base(db: &[u8]) -> Self {
        let raw = fs::read("../../private_registration/rows/ids.bin").unwrap();
        assert_eq!(
            hex(&Sha256::digest(&raw)),
            "300a224c05d31e8961c84355804f8db5ccf18640f70ef9902b1dd3f4c28770a6"
        );
        let order: Vec<u32> = raw
            .chunks_exact(4)
            .map(|s| u32::from_le_bytes(s.try_into().unwrap()))
            .collect();
        assert_eq!(order.len(), N);
        let mut seen = vec![false; N];
        let mut ordered = Vec::with_capacity(128 * N);
        for &key in &order {
            let k = key as usize;
            assert!(!seen[k]);
            seen[k] = true;
            ordered.extend_from_slice(&db[128 * k..][..128]);
        }
        assert_eq!(
            hex(&Sha256::digest(&ordered)),
            "6b812ac792b9e22cb1f08e990c327db3e57fca92f9d108e79f4a0947dba9d58a"
        );
        Self {
            order,
            ordered,
            boxes: vec![[0; 256]; POINT],
            sampler: Default::default(),
        }
    }
    pub fn build(db: &[u8]) -> Self {
        let mut a = Self::base(db);
        for level in 1..=19 {
            let b = 1 << level;
            for left in (0..=N - b).step_by(b) {
                let mid = left + b / 2;
                if level == 1 {
                    let r = &mut a.boxes[mid];
                    for d in 0..128 {
                        let x = a.ordered[128 * left + d];
                        let y = a.ordered[128 * (left + 1) + d];
                        r[d] = x.min(y);
                        r[128 + d] = x.max(y);
                    }
                } else {
                    let mut r = a.boxes[mid - b / 4];
                    merge(&mut r, &a.boxes[mid + b / 4]);
                    a.boxes[mid] = r;
                }
            }
        }
        a
    }
    pub fn audit(&self, db: &[u8]) {
        for (i, &id) in self.order.iter().enumerate() {
            assert_eq!(
                &db[id as usize * 128..][..128],
                &self.ordered[i * 128..][..128]
            );
        }
        for mid in 1..N {
            let h = lowbit(mid);
            if mid + h > N {
                continue;
            }
            for j in 0..128 {
                let get = |p: usize, high: usize| {
                    if h == 1 {
                        self.ordered[128 * p + j]
                    } else {
                        self.boxes[p][j + high]
                    }
                };
                let (a, b) = if h == 1 {
                    (mid - 1, mid)
                } else {
                    (mid - h / 2, mid + h / 2)
                };
                assert_eq!(self.boxes[mid][j], get(a, 0).min(get(b, 0)));
                assert_eq!(self.boxes[mid][128 + j], get(a, 128).max(get(b, 128)));
            }
        }
    }
    pub fn save(&self, dir: &Path) {
        fs::write(dir.join("index.bin"), self.boxes.as_flattened()).unwrap();
    }
    pub fn read(dir: &Path, db: &[u8], stored: bool) -> Self {
        let mut x = Self::base(db);
        use std::io::Read;
        let mut file = fs::File::open(dir.join("index.bin")).unwrap();
        assert_eq!(file.metadata().unwrap().len(), (256 * POINT) as u64);
        file.read_exact(x.boxes.as_flattened_mut()).unwrap();
        x.sampler = super::transform::Sampler::load(dir, stored);
        x
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn aligned_nonpower() {
        for l in [0, 1, 3, 63, 251, 999_000] {
            for b in 1..=1000 {
                let mut next = l;
                decompose(l, l + b, |a, s| {
                    assert_eq!(a, next);
                    assert_eq!(a % s, 0);
                    if s > 1 {
                        assert_eq!(s, 2 * lowbit(a + s / 2));
                    }
                    next += s;
                });
                assert_eq!(next, l + b);
            }
        }
    }
}
