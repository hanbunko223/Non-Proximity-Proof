use super::index::*;
use rayon::prelude::*;
use serde::Serialize;
use std::time::Instant;

#[inline(always)]
pub fn dist(x: &[u8], q: &[u8]) -> u32 {
    assert_eq!(x.len(), 128);
    assert_eq!(q.len(), 128);
    (0..128)
        .map(|j| {
            let v = x[j].abs_diff(q[j]) as u32;
            v * v
        })
        .sum()
}
#[inline(always)]
pub fn bound(x: &[u8; 256], q: &[u8]) -> u32 {
    assert_eq!(q.len(), 128);
    (0..128)
        .map(|j| {
            let v = (x[j].saturating_sub(q[j]) | q[j].saturating_sub(x[j + 128])) as u32;
            v * v
        })
        .sum()
}
#[derive(Default, Serialize, Debug, Clone)]
pub struct Metrics {
    pub visited: usize,
    pub boxes: usize,
    pub points: usize,
    pub covered: usize,
    pub records: usize,
    pub threshold: u32,
    pub strict: usize,
    pub scan_s: f64,
    pub box_bounds_s: f64,
    pub traverse_s: f64,
}
pub struct Cover {
    pub stats: Metrics,
    pub answers: Vec<u32>,
    pub active: Vec<u8>,
    pub gaps: Vec<i64>,
}
impl Index {
    pub fn search(&self, q: &[u8]) -> Cover {
        let start = Instant::now();
        // Match the frozen exact benchmark: resolve cutoff ties by original row ID.
        let mut scores = vec![0u32; SITES];
        let mut top: Vec<u64> = scores[POINT..]
            .par_chunks_mut(8192)
            .enumerate()
            .flat_map_iter(|(chunk, output)| {
                let mut best = Vec::with_capacity(output.len());
                let off = chunk * 8192;
                for (j, v) in output.iter_mut().enumerate() {
                    let i = off + j;
                    *v = dist(&self.ordered[i * 128..][..128], q);
                    best.push(((*v as u64) << 32) | self.order[i] as u64);
                }
                if best.len() > 100 {
                    best.select_nth_unstable(99);
                    best.truncate(100);
                }
                best
            })
            .collect();
        top.select_nth_unstable(99);
        top.truncate(100);
        let threshold = (top[99] >> 32) as u32;
        let strict = top
            .iter()
            .filter(|v| (**v >> 32) < threshold as u64)
            .count();
        let mut answers: Vec<_> = top.iter().map(|&v| v as u32).collect();
        answers.sort_unstable();
        let mut positions: Vec<usize> = answers
            .iter()
            .map(|&i| self.pos[i as usize] as usize)
            .collect();
        positions.sort_unstable();
        let scan_s = start.elapsed().as_secs_f64();
        // The authentication sumcheck needs all virtual record values, including
        // records not selected by the traversal. Count and time this explicitly.
        let t = Instant::now();
        scores[..POINT]
            .par_iter_mut()
            .zip(&self.boxes)
            .for_each(|(s, b)| *s = bound(b, q));
        let gaps: Vec<i64> = scores
            .into_par_iter()
            .map(|x| x as i64 - threshold as i64)
            .collect();
        let box_bounds_s = t.elapsed().as_secs_f64();
        let mut out = Cover {
            stats: Metrics {
                threshold,
                strict,
                scan_s,
                box_bounds_s,
                ..Default::default()
            },
            answers,
            active: vec![0; SITES],
            gaps,
        };
        fn visit(o: &mut Cover, node: usize, start: usize, end: usize, ans: &[usize]) {
            o.stats.visited += 1;
            if ans.is_empty() && o.gaps[node] >= 0 {
                o.stats.boxes += 1;
                o.stats.covered += end - start;
                o.active[node] = 1;
                return;
            }
            if end - start <= 4 {
                assert!(node >= LEAVES);
                for j in start..end {
                    assert!(o.gaps[POINT + j] >= 0 || ans.contains(&j));
                    o.active[POINT + j] = 1;
                    o.stats.points += 1;
                }
            } else {
                let mid = (start + end) / 2;
                let n = ans.partition_point(|&p| p < mid);
                visit(o, node * 2, start, mid, &ans[..n]);
                visit(o, node * 2 + 1, mid, end, &ans[n..]);
            }
        }
        let t = Instant::now();
        visit(&mut out, 1, 0, N, &positions);
        out.stats.traverse_s = t.elapsed().as_secs_f64();
        out.stats.records = out.stats.boxes + out.stats.points;
        assert_eq!(out.stats.covered + out.stats.points, N);
        out
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn extremes_and_cutoff() {
        let x = [0u8; 256];
        let q = [255u8; 128];
        assert_eq!(bound(&x, &q), 8_323_200);
        let mut box1 = x;
        box1[128..].fill(255);
        assert_eq!(bound(&box1, &q), 0);
        let mut q = [0u8; 128];
        q[0] = 222;
        q[1] = 12;
        q[2] = 4;
        q[3] = 4;
        assert_eq!(bound(&x, &q), 49460);
        q[4] = 1;
        assert_eq!(bound(&x, &q), 49461);
        assert_eq!(dist(&x[..128], &q), 49461);
    }
}
