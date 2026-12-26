//! No geometry, cluster routing or interval choice. Materialize every exact
//! squared distance once, select by (distance, original ID), keep every gap.
use super::*;

const IDS: &str = "300a224c05d31e8961c84355804f8db5ccf18640f70ef9902b1dd3f4c28770a6";
const K: usize = 100;
const DIMS: usize = 128;

pub struct Rows {
    data: Vec<u8>,
    ids: Vec<u32>,
    positions: Vec<usize>,
}

pub struct Scan {
    pub raw: Vec<u8>,
    pub gaps: Vec<i64>,
    pub cutoff: u64,
}

fn select(mut top: Vec<u64>) -> (Vec<u32>, u64) {
    top.select_nth_unstable(K - 1);
    let cutoff = top[K - 1] >> 32;
    let mut ids: Vec<_> = top[..K].iter().map(|&v| v as u32).collect();
    ids.sort_unstable();
    (ids, cutoff)
}

impl Rows {
    pub fn read(dir: &Path) -> Self {
        let (original, data) = database::rows(dir);
        let ids: Vec<_> = database::pinned(dir, "ids.bin", IDS)
            .chunks_exact(4)
            .map(|x| u32::from_le_bytes(x.try_into().unwrap()))
            .collect();
        assert_eq!(ids.len(), N);
        let mut positions = vec![N; N];
        for (i, &id) in ids.iter().enumerate() {
            let id = id as usize;
            assert!(id < N && positions[id] == N);
            positions[id] = i;
            assert_eq!(original[id * DIMS..][..DIMS], data[i * DIMS..][..DIMS]);
        }
        layout::check_bounds(&data);
        Self {
            data,
            ids,
            positions,
        }
    }

    pub fn query(&self, q: &[i8]) -> Scan {
        assert_eq!(q.len(), DIMS);
        let query: [u8; DIMS] = std::array::from_fn(|i| q[i] as u8 ^ 128);
        let mut gaps = vec![0i64; N];
        // Every global top-100 row is in the top 100 of its own chunk.
        let top = gaps
            .par_chunks_mut(8192)
            .enumerate()
            .flat_map_iter(|(chunk, dst)| {
                let mut local = Vec::with_capacity(dst.len());
                for (j, d) in dst.iter_mut().enumerate() {
                    let i = chunk * 8192 + j;
                    let dist = database::distance(&self.data[i * DIMS..][..DIMS], &query);
                    *d = dist as i64;
                    local.push((dist << 32) | self.ids[i] as u64);
                }
                if local.len() > K {
                    local.select_nth_unstable(K - 1);
                    local.truncate(K);
                }
                local
            })
            .collect();
        let (answers, cutoff) = select(top);
        gaps.par_iter_mut().for_each(|d| *d -= cutoff as i64);
        let mut raw = Vec::with_capacity(PUB);
        for digest in [database::CD, database::CF] {
            for j in (0..64).step_by(2) {
                raw.push(u8::from_str_radix(&digest[j..j + 2], 16).unwrap());
            }
        }
        raw.extend(q.iter().map(|&v| v as u8));
        raw.extend((K as u32).to_le_bytes());
        for id in answers {
            raw.extend(id.to_le_bytes());
            let pos = self.positions[id as usize];
            raw.extend(self.data[pos * DIMS..][..DIMS].iter().map(|&v| v ^ 128));
        }
        Scan { raw, gaps, cutoff }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cutoff_ties_use_original_id() {
        let mut keys: Vec<_> = (0..105u64).rev().map(|i| (49461u64 << 32) | i).collect();
        keys.push((49460u64 << 32) | 111);
        let (ids, t) = select(keys);
        assert_eq!(t, 49461);
        assert_eq!(ids, (0..99).chain([111]).collect::<Vec<_>>());
        assert_eq!(database::distance(&[255; 128], &[0; 128]), 128 * 255 * 255);
    }
}
