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
use crate::transform::*;
#[derive(Default, Clone, Debug, Serialize)]
pub struct Metrics {
    pub threshold: u32,
    pub strict: usize,
    pub intervals: usize,
    pub records: usize,
    pub boxes: usize,
    pub covered: usize,
    pub box_tiles: usize,
    pub box_singles: usize,
    pub moments: usize,
    pub projected_intervals: usize,
    pub projected_tiles: usize,
    pub exact_tiles: usize,
    pub rank_evaluations: usize,
    pub projection_bytes: usize,
    pub projection_samples: usize,
    pub projection_distinct: usize,
    pub tests: usize,
    pub merges: usize,
    pub guards: usize,
    pub lower_repairs: usize,
    pub upper_outliers: usize,
    pub slack_splits: usize,
    pub actual_sigma_increments: usize,
    pub probe_exact_rows: usize,
    pub repaired_intervals: usize,
    pub scan_s: f64,
    pub search_s: f64,
    pub packing_s: f64,
    pub box_grid_s: f64,
}
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct Row {
    pub m: usize,
    pub z: bool,
    pub u: i64,
    pub v: u64,
    pub delta: u64,
    pub exc: bool,
}
#[derive(Clone, Debug)]
pub struct Span {
    pub a: usize,
    pub b: usize,
    pub test: Test,
}
#[derive(Clone, Copy, Debug)]
pub enum Test {
    Box,
    Moment(u64),
    Exc,
}
#[allow(dead_code)]
pub struct Cover {
    pub answers: Vec<u32>,
    pub rows: Vec<Row>,
    pub spans: Vec<Span>,
    pub stats: Metrics,
    pub gaps: Vec<i64>,
}
fn moments(g: &[i64]) -> (i64, u64) {
    let mut u = 0;
    let mut v = 0;
    for &x in g {
        u += x;
        v += (x * x) as u64;
    }
    (u, v)
}
pub fn ok(u: i64, v: u64, m: usize) -> bool {
    u >= 0 && (u as i128).pow(2) >= (m - 1) as i128 * v as i128
}
fn point_box(x: &[u8]) -> [u8; 256] {
    let mut v = [0; 256];
    v[..128].copy_from_slice(x);
    v[128..].copy_from_slice(x);
    v
}
impl Index {
    fn tile_box(&self, a: usize, n: usize) -> [u8; 256] {
        if n == 1 {
            point_box(&self.ordered[a * 128..][..128])
        } else {
            self.boxes[a + n / 2]
        }
    }
    // The largest aligned tile containing the middle can already intersect the ball.
    // Stopping then is safe because every enlargement only lowers the box bound.
    pub fn pass_box(&self, a: usize, b: usize, q: &[u8], cut: u32, stats: &mut Metrics) -> bool {
        let bits = usize::BITS - (a ^ (b - 1)).leading_zeros();
        if bits >= 3 {
            let mid = ((b - 1) >> (bits - 1)) << (bits - 1);
            let n = 1 << ((mid - a).max(b - mid).ilog2());
            let start = if mid - a >= b - mid { mid - n } else { mid };
            if start % n == 0 && n >= 2 && bound(&self.boxes[start + n / 2], q) < cut {
                return false;
            }
        }
        let mut v = [0; 256];
        v[..128].fill(255);
        decompose(a, b, |p, n| {
            stats.merges += 1;
            merge(&mut v, &self.tile_box(p, n))
        });
        bound(&v, q) >= cut
    }
}
#[derive(Default)]
struct Run {
    stats: Metrics,
    spans: Vec<Span>,
}
struct Search<'a> {
    idx: &'a Index,
    gaps: &'a [i64],
    q: &'a [u8],
    cut: u32,
    draw: &'a Draw,
    qvec: [i32; 128],
    bias: i64,
}
impl Search<'_> {
    fn run(&self, start: usize, end: usize, stored: bool, guard: bool) -> Run {
        let mut out = Run::default();
        if start == end {
            return out;
        }
        let mut memo: Vec<Option<(i64, u64)>> = vec![None; ((end - start) >> 6) + 2];
        let mut work = [(0u64, 0u16); T * 512];
        let s = &mut out.stats;
        let mut low_flags = std::collections::HashSet::new();
        let mut check = |a: usize, b: usize| -> Option<Test> {
            s.tests += 1;
            if self.idx.pass_box(a, b, self.q, self.cut, s) {
                return Some(Test::Box);
            }
            let m = b - a;
            // The native-only sweep may reject an impossible candidate before projecting.
            // The proof benchmark always uses the stored summaries first.
            let fast = if !stored {
                let (u, v) = moments(&self.gaps[a..b]);
                if !ok(u, v, m) {
                    return None;
                }
                Some((u, v))
            } else {
                None
            };
            let mut sum = 0i64;
            let mut high = 0i128;
            decompose(a, b, |p, n| {
                if n <= 64 {
                    s.probe_exact_rows += n;
                    let (u, v) = moments(&self.gaps[p..p + n]);
                    sum += u;
                    high += v as i128 * DEN;
                } else {
                    let l = n.ilog2() as usize;
                    let slot = (p + n / 2 - start) >> 6;
                    let (u, c) = *memo[slot].get_or_insert_with(|| {
                        s.rank_evaluations += 1;
                        s.projection_bytes += bytes(n);
                        s.projection_samples += SAMPLES;
                        s.projection_distinct +=
                            self.draw.mult[l].iter().filter(|&&k| k != 0).count();
                        if stored {
                            project(
                                self.idx.sampler.block(p, l),
                                &self.qvec,
                                self.bias,
                                l,
                                self.draw,
                                &mut work,
                            )
                        } else {
                            let g = &self.gaps[p..p + n];
                            let u = g.iter().sum();
                            (
                                u,
                                factor(g, u, &self.idx.sampler.diag[l], l, self.draw, &mut work),
                            )
                        }
                    });
                    sum += u;
                    high += ((c as i128).pow(2) << (18 - 2 * l))
                        + (u as i128).pow(2) * (DEN / n as i128);
                }
            });
            let lh = (sum as i128).pow(2) * DEN;
            if sum < 0 || lh < (m - 1) as i128 * high {
                return None;
            }
            let (u, v) = fast.unwrap_or_else(|| moments(&self.gaps[a..b]));
            assert_eq!(sum, u);
            if !ok(u, v, m) {
                s.guards += 1;
                if guard {
                    return None;
                }
            }
            if high < v as i128 * DEN {
                s.lower_repairs += 1;
                low_flags.insert((a, b));
            }
            if m as i128 * high > (2 * m as i128 * v as i128 - (u as i128).pow(2)) * DEN {
                s.upper_outliers += 1;
            }
            // Certify an integral upper bound. A projection below truth may never hide
            // a negative gap. The sumcheck will recompute V independently in the proof.
            let delta = (high / DEN - v as i128).clamp(0, (1 << 48) - 1) as u64;
            Some(Test::Moment(delta))
        };
        let mut a = start;
        while a < end {
            let mut pass = a + 1;
            let mut fail = end.min(a + LIMIT) + 1;
            let mut best = Test::Moment(0);
            while pass + 1 < fail {
                let mid = (pass + fail) / 2;
                if let Some(t) = check(a, mid) {
                    pass = mid;
                    best = t
                } else {
                    fail = mid;
                }
            }
            out.spans.push(Span {
                a,
                b: pass,
                test: best,
            });
            a = pass;
        }
        out.stats.repaired_intervals = out
            .spans
            .iter()
            .filter(|i| low_flags.contains(&(i.a, i.b)))
            .count();
        out
    }
}
fn emit_moment(g: &[i64], delta: u64, r: &mut Vec<Row>, s: &mut Metrics) {
    let m = g.len();
    let (u, v) = moments(g);
    assert!(ok(u, v + delta, m));
    let slack = (u as i128).pow(2) - (m - 1) as i128 * (v + delta) as i128;
    if u >= 1 << 32 || slack >= 1 << 48 {
        assert!(m > 1);
        s.slack_splits += 1;
        emit_moment(&g[..m / 2], 0, r, s);
        emit_moment(&g[m / 2..], 0, r, s);
    } else {
        s.actual_sigma_increments += usize::from(delta != 0);
        r.push(Row {
            m,
            z: false,
            u,
            v,
            delta,
            exc: false,
        });
    }
}
impl Index {
    pub fn search(&self, q: &[u8], stored: bool) -> Cover {
        self.analyze(q, stored, true)
    }
    pub fn analyze(&self, q: &[u8], stored: bool, guard: bool) -> Cover {
        assert!(guard || stored);
        let start = Instant::now();
        let mut gaps = vec![0i64; SITES];
        let resolve = |(chunk, output): (usize, &mut [i64])| {
            let mut candidates = Vec::with_capacity(output.len());
            for (j, v) in output.iter_mut().enumerate() {
                let i = chunk * 8192 + j;
                let d = dist(&self.ordered[i * 128..][..128], q);
                *v = d as i64;
                candidates.push(((d as u64) << 32) | self.order[i] as u64);
            }
            candidates.select_nth_unstable(99);
            candidates.truncate(100);
            candidates
        };
        let mut top: Vec<u64> = if stored {
            gaps[POINT..]
                .par_chunks_mut(8192)
                .enumerate()
                .flat_map_iter(resolve)
                .collect()
        } else {
            gaps[POINT..]
                .chunks_mut(8192)
                .enumerate()
                .flat_map(resolve)
                .collect()
        };
        top.select_nth_unstable(99);
        top.truncate(100);
        let cut = (top[99] >> 32) as u32;
        let mut answers: Vec<_> = top.iter().map(|&x| x as u32).collect();
        answers.sort_unstable();
        let mut strict = vec![];
        for (j, v) in gaps[POINT..].iter_mut().enumerate() {
            *v -= cut as i64;
            if *v < 0 {
                strict.push(j);
            }
        }
        let mut stats = Metrics {
            threshold: cut,
            strict: strict.len(),
            scan_s: start.elapsed().as_secs_f64(),
            ..Default::default()
        };
        let clock = Instant::now();
        let draw = Draw::new(&self.sampler.root, q, cut, &answers);
        let qvec = std::array::from_fn(|j| -2 * (q[j] as i32 - 128));
        let bias = q.iter().map(|&x| (x as i64 - 128).pow(2)).sum::<i64>() - cut as i64;
        let mut ranges = Vec::new();
        let mut a = 0;
        for &j in &strict {
            ranges.push((a, j));
            a = j + 1;
        }
        ranges.push((a, N));
        let probe = Search {
            idx: self,
            gaps: &gaps[POINT..],
            q,
            cut,
            draw: &draw,
            qvec,
            bias,
        };
        let runs: Vec<_> = if stored {
            ranges
                .par_iter()
                .map(|&(a, b)| probe.run(a, b, true, guard))
                .collect()
        } else {
            ranges
                .iter()
                .map(|&(a, b)| probe.run(a, b, false, guard))
                .collect()
        };
        let mut spans = vec![];
        for (i, r) in runs.into_iter().enumerate() {
            let m = r.stats;
            stats.repaired_intervals += m.repaired_intervals;
            stats.tests += m.tests;
            stats.merges += m.merges;
            stats.rank_evaluations += m.rank_evaluations;
            stats.projection_bytes += m.projection_bytes;
            stats.projection_samples += m.projection_samples;
            stats.projection_distinct += m.projection_distinct;
            stats.guards += m.guards;
            stats.lower_repairs += m.lower_repairs;
            stats.upper_outliers += m.upper_outliers;
            stats.probe_exact_rows += m.probe_exact_rows;
            spans.extend(r.spans);
            if i < strict.len() {
                let a = strict[i];
                spans.push(Span {
                    a,
                    b: a + 1,
                    test: Test::Exc,
                });
            }
        }
        stats.search_s = clock.elapsed().as_secs_f64();
        stats.intervals = spans.len();
        if !guard {
            return Cover {
                answers,
                gaps,
                spans,
                stats,
                rows: vec![],
            };
        }
        let clock = Instant::now();
        // Dense virtual grid only needed for the WHIR proof. It is not hidden setup work.
        if stored {
            gaps[..POINT]
                .par_iter_mut()
                .zip(&self.boxes)
                .for_each(|(v, b)| *v = bound(b, q) as i64 - cut as i64);
        }
        stats.box_grid_s = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let mut rows = vec![];
        let mut next = 0;
        for r in &spans {
            let (a, b) = (r.a, r.b);
            assert_eq!(a, next);
            next = b;
            let g = &gaps[POINT + a..POINT + b];
            match r.test {
                Test::Exc => {
                    assert!(g.len() == 1 && g[0] < 0);
                    rows.push(Row {
                        m: 1,
                        z: false,
                        u: g[0],
                        v: g[0].unsigned_abs().pow(2),
                        delta: 0,
                        exc: true,
                    });
                }
                Test::Box => {
                    stats.boxes += 1;
                    stats.covered += b - a;
                    decompose(a, b, |p, n| {
                        if n == 1 {
                            stats.box_singles += 1;
                            emit_moment(&gaps[POINT + p..POINT + p + 1], 0, &mut rows, &mut stats);
                        } else {
                            let mid = p + n / 2;
                            assert_eq!(2 * lowbit(mid), n);
                            stats.box_tiles += 1;
                            let u = if stored {
                                gaps[mid]
                            } else {
                                bound(&self.boxes[mid], q) as i64 - cut as i64
                            };
                            assert!(u >= 0);
                            rows.push(Row {
                                m: n,
                                z: true,
                                u,
                                v: u.unsigned_abs().pow(2),
                                delta: 0,
                                exc: false,
                            });
                        }
                    });
                }
                Test::Moment(delta) => {
                    let mut any = false;
                    stats.moments += 1;
                    decompose(a, b, |_, n| {
                        if n <= 64 {
                            stats.exact_tiles += 1
                        } else {
                            stats.projected_tiles += 1;
                            any = true
                        }
                    });
                    stats.projected_intervals += usize::from(any);
                    emit_moment(g, delta, &mut rows, &mut stats);
                }
            }
        }
        assert_eq!(next, N);
        stats.records = rows.len();
        stats.packing_s = clock.elapsed().as_secs_f64();
        Cover {
            answers,
            gaps,
            stats,
            spans,
            rows,
        }
    }
    // Independent direct checker outside the timed path.
    #[allow(dead_code)]
    pub fn audit_cover(&self, c: &Cover, q: &[u8]) {
        assert_eq!(c.spans.len(), c.stats.intervals);
        let mut next = 0;
        let mut exc = 0;
        for span in &c.spans {
            assert!(span.a == next && span.b > span.a && span.b <= N && span.b - span.a <= LIMIT);
            next = span.b;
            let g = &c.gaps[POINT + span.a..POINT + span.b];
            match span.test {
                Test::Exc => {
                    assert!(g.len() == 1 && g[0] < 0);
                    assert!(c.answers.contains(&self.order[span.a]));
                    exc += 1;
                }
                Test::Box => {
                    let mut v = [0; 256];
                    v[..128].fill(255);
                    for i in span.a..span.b {
                        merge(&mut v, &point_box(&self.ordered[128 * i..][..128]));
                    }
                    assert!(bound(&v, q) >= c.stats.threshold && g.iter().all(|&x| x >= 0));
                }
                Test::Moment(d) => {
                    let u: i128 = g.iter().map(|&x| x as i128).sum();
                    let v: i128 = g.iter().map(|&x| (x as i128).pow(2)).sum();
                    assert!(
                        g.iter().all(|&x| x >= 0)
                            && u * u >= (g.len() - 1) as i128 * (v + d as i128)
                    );
                }
            }
        }
        assert_eq!(next, N);
        assert_eq!(exc, c.stats.strict);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn boundaries() {
        assert!(ok(0, 0, 1) && ok(1, 1, 1) && !ok(-1, 1, 1));
        assert!(ok(1, 1, 2));
        assert!(!ok(2, 10, 2));
        assert_eq!(dist(&[0; 128], &[255; 128]), 8_323_200);
        assert_eq!(bound(&[0; 256], &[255; 128]), 8_323_200);
        let q = [128; 128];
        let mut b = [128; 256];
        b[0] = 129;
        b[128] = 129;
        assert_eq!(bound(&b, &q), 1);
    }
}
