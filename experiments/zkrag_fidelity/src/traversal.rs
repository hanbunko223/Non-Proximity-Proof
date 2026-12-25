use super::*;
use crate::{pcs::*, queue::choose, search::Trace};
type Pair = [V; 2];
struct Table {
    p: Pair,
    m: usize,
    pos: std::collections::HashMap<usize, usize>,
}
fn wirelist(n: usize, fnc: impl Fn(usize) -> (usize, usize)) -> Vec<(usize, usize)> {
    (0..n).map(fnc).collect()
}

impl Session<'_> {
    // One subtable for the whole search. The maximal number of distinct nodes
    // is at most one plus the public number of neighbor slots. Zero is a
    // registered dummy, with distance INF. No unique-count header is sent.
    fn distances(
        &mut self,
        graph: Option<&Graph>,
        q: &[u8],
        tr: &Trace,
        m: usize,
        answer: &[(usize, Vec<u8>)],
    ) -> Table {
        let now = Instant::now();
        let mut ids = vec![];
        let mut pos = std::collections::HashMap::new();
        if self.pr {
            ids = tr.d.keys().copied().collect();
            ids.sort_unstable();
            assert!(ids.len() < m);
            for (i, &id) in ids.iter().enumerate() {
                pos.insert(id, i);
            }
            pos.insert(0, ids.len());
            ids.resize(m, 0);
        }
        let id = self.ints(m, &ids);
        let mut cols = vec![id];
        for j in 0..D {
            cols.push(self.hint(m, |_, i| f(graph.unwrap().col(ids[i], j + 1))))
        }
        self.hybrid(0, &cols, &ids, m);
        let valid = self.hint(m, |_, i| f((ids[i] != 0) as usize));
        let inv = self.hint(m, |_, i| f(ids[i]).invert().unwrap_or(F::ZERO));
        self.zero("zero ID", 2, &[valid, id], |x| (F::ONE - x[0]) * x[1]);
        self.zero("inverse ID", 2, &[valid, id, inv], |x| x[0] - x[1] * x[2]);
        let dist = self.hint(m, |_, i| {
            if ids[i] == 0 {
                f(INF)
            } else {
                f(tr.d[&ids[i]])
            }
        });
        let mut vs = cols[1..].to_vec();
        vs.extend([valid, dist, self.one(m)]);
        let query: Vec<F> = q.iter().map(|&a| f(a as usize)).collect();
        self.zero("squared Euclidean distances", 3, &vs, |x| {
            let v: F = x[..D]
                .iter()
                .zip(&query)
                .map(|(a, b)| (*a - *b).square())
                .sum();
            x[D] * v + (x[D + 2] - x[D]) * f(INF) - x[D + 1]
        });
        // Bind the public vectors, as well as IDs, to the shared subtable.
        let k = answer.len();
        let mut req = vec![self.public(k, |i| f(answer[i].0))];
        for j in 0..D {
            req.push(self.public(k, |i| f(answer[i].1[j] as usize)))
        }
        self.lookup(&cols, &req, m, k, false, |_, i| pos[&answer[i].0]);
        self.elapsed("subtable_s", now);
        Table {
            p: [id, dist],
            m,
            pos,
        }
    }
    fn metric(&mut self, t: &Table, id: V, n: usize) -> Pair {
        let d = self.hint(n, |s, i| s.a(t.p[1], t.pos[&s.num(id, i)]));
        self.lookup(&t.p, &[id, d], t.m, n, false, |s, i| t.pos[&s.num(id, i)]);
        [id, d]
    }
    fn edges(
        &mut self,
        graph: Option<&Graph>,
        t: &Table,
        h: usize,
        r: usize,
        rows: &[usize],
    ) -> (Pair, Pair) {
        let width = if h == 0 { 64 } else { 32 };
        let id = self.hint(r, |_, i| f(graph.unwrap().edge(rows[i])[1] as usize));
        let mut tab = vec![self.public(r, |_| f(h)), id];
        for j in 0..64 {
            tab.push(if j < width {
                self.hint(r, |_, i| f(graph.unwrap().edge(rows[i])[j + 2] as usize))
            } else {
                self.public(r, |_| F::ZERO)
            });
        }
        self.hybrid(1, &tab, rows, r);
        // Adjacency is stored in columns for HybridLookup but visited in row order.
        let n = r * width;
        let v = self.hint(n, |s, i| s.a(tab[2 + i % width], i / width));
        let weights = eqv(&self.coins(log(n)));
        let mut vs = vec![v, self.public(n, |i| weights[i])];
        for j in 0..width {
            vs.push(tab[2 + j]);
            vs.push(self.public(r, |i| weights[i * width + j]));
        }
        self.sum("adjacency layout", F::ZERO, 2, &vs, |x| {
            x[0] * x[1] - x[2..].chunks_exact(2).map(|a| a[0] * a[1]).sum::<F>()
        });
        (self.metric(t, id, r), self.metric(t, v, n))
    }
    fn greedy(&mut self, src: Pair, nb: Pair, r: usize) {
        let n = r * 32;
        let (mut best, mut scores, mut flags) = (vec![], vec![], vec![]);
        if self.pr {
            let mut id = 0;
            let mut d = 0;
            for i in 0..n {
                if i % 32 == 0 {
                    id = self.num(src[0], i / 32);
                    d = self.num(src[1], i / 32);
                }
                let flag = self.num(nb[1], i) < d;
                if flag {
                    id = self.num(nb[0], i);
                    d = self.num(nb[1], i);
                }
                best.push(id);
                scores.push(d);
                flags.push(flag as usize);
            }
        }
        let b = [self.ints(n, &best), self.ints(n, &scores)];
        let flag = self.ints(n, &flags);
        self.bit(flag);
        for j in 0..2 {
            let pre = self.hint(n, |s, i| {
                if i % 32 == 0 {
                    s.a(src[j], i / 32)
                } else {
                    s.a(b[j], i - 1)
                }
            });
            self.wire(src[j], pre, &wirelist(r, |i| (i, 32 * i)));
            self.wire(
                b[j],
                pre,
                &(1..n)
                    .filter(|i| i % 32 != 0)
                    .map(|i| (i - 1, i))
                    .collect::<Vec<_>>(),
            );
            self.gate(n, "running best", 2, &[b[j], flag, nb[j], pre], |x| {
                x[0] - choose(x[1], x[2], x[3])
            });
            if j == 1 {
                self.bound(n, 24, 2, &[flag, pre, nb[1]], |x| {
                    choose(x[0], x[1] - x[2] - F::ONE, x[2] - x[1])
                });
                let last = self.hint(r, |s, i| s.a(b[j], 32 * i + 31));
                self.wire(b[j], last, &wirelist(r, |i| (32 * i + 31, i)));
                let more = self.public(r, |i| f((i + 1 < r) as usize));
                self.bound(r, 24, 1, &[src[1], last, more], |x| x[0] - x[1] - x[2]);
            } else {
                self.wire(
                    b[0],
                    src[0],
                    &wirelist(r, |i| (32 * i + 31, (i + 1).min(r - 1))),
                );
            }
        }
    }
    // Membership selector, including both the initial entry and nil as visited.
    fn membership(&mut self, id: V, src: V, n: usize) -> V {
        let start = Instant::now();
        let m = n + 2;
        let v = self.hint(m, |s, i| match i {
            0 => F::ZERO,
            1 => s.a(src, 0),
            _ => s.a(id, i - 2),
        });
        self.value(v, 0, F::ZERO);
        self.wire(src, v, &[(0, 1)]);
        self.wire(id, v, &wirelist(n, |i| (i, i + 2)));
        let mut order = Vec::new();
        let mut flags = Vec::new();
        if self.pr {
            order = (0..m).collect();
            order.sort_by_key(|&i| (self.num(v, i), i));
            flags.resize(m, 0);
            for j in 0..m {
                let i = order[j];
                if j == 0 || self.num(v, i) != self.num(v, order[j - 1]) {
                    flags[i] = 1;
                }
            }
        }
        let a = self.ints(m, &flags);
        self.bit(a);
        let time = self.seq(m);
        let ts = self.ints(m, &order);
        let first = self.hint(m, |s, i| s.a(a, order[i]));
        let sorted = self.hint(m, |s, i| s.a(v, order[i]));
        self.lookup(&[v, time, a], &[sorted, ts, first], m, m, true, |_, i| {
            order[i]
        });
        self.value(first, 0, F::ONE);
        let prev = self.shift(sorted, m);
        let before = self.shift(ts, m);
        let mid = self.public(m, |i| f((i > 0) as usize));
        self.bound(m, 20, 2, &[mid, sorted, prev, first], |x| {
            x[0] * (x[1] - x[2] - x[3])
        });
        self.gate(m, "repeat visit", 2, &[first, sorted, prev], |x| {
            (F::ONE - x[0]) * (x[1] - x[2])
        });
        self.bound(m, log(m), 2, &[first, ts, before], |x| {
            (F::ONE - x[0]) * (x[1] - x[2] - F::ONE)
        });
        let fresh = self.section(a, 2, n);
        self.elapsed("membership_s", start);
        fresh
    }
    fn inserts(&mut self, t: &Table, n: usize, fresh: V, nb: Pair, src: Pair, init: usize) -> Pair {
        let id = self.derive(n, "insertions", 2, &[fresh, nb[0]], |x| x[0] * x[1]);
        let v = self.hint(n + init, |s, i| {
            if i == 0 {
                s.a(src[0], 0)
            } else if i < init {
                F::ZERO
            } else {
                s.a(id, i - init)
            }
        });
        self.wire(id, v, &wirelist(n, |i| (i, i + init)));
        self.wire(src[0], v, &[(0, 0)]);
        if init > 1 {
            let p = self.public(init + n, |i| f((i > 0 && i < init) as usize));
            self.zero("dummy seeds", 2, &[v, p], |x| x[0] * x[1]);
        }
        self.metric(t, v, n + init)
    }
    fn base(&mut self, t: &Table, tr: &Trace, src: Pair, nb: Pair, count: usize, p: &Statement) {
        let n = count * 64;
        let ef = p.ef;
        let fresh = self.membership(nb[0], src[0], n);
        let [ci, cd] = self.inserts(t, n, fresh, nb, src, 1);
        let [ri, rd] = self.inserts(t, n, fresh, nb, src, ef);
        let (mut c, mut r, mut stop) = (vec![], vec![], vec![]);
        if self.pr {
            use std::collections::HashMap;
            let entry = self.num(src[0], 0);
            let mut cp = HashMap::from([(entry, 0)]);
            let mut rp = cp.clone();
            let mut used = vec![false; n + 1];
            let mut pop = 0;
            for j in 0..n {
                if j % 64 == 0 {
                    let ix = cp[&self.num(src[0], j / 64)];
                    assert!(!used[ix]);
                    used[ix] = true;
                    c.push(ix);
                }
                if self.num(fresh, j) == 0 {
                    r.push(j + ef);
                    continue;
                }
                let a = self.num(nb[0], j);
                cp.insert(a, j + 1);
                rp.insert(a, j + ef);
                if cp.len() <= ef {
                    r.push(cp.len() - 1)
                } else {
                    r.push(rp[&tr.popped[pop]]);
                    pop += 1;
                }
            }
            assert_eq!(pop, tr.popped.len());
            c.extend((0..=n).filter(|&j| !used[j]));
            for &(_, i) in &tr.final_r {
                r.push(rp[&i]);
            }
            let mut pos = vec![0; r.len()];
            for (i, &j) in r.iter().enumerate() {
                pos[j] = i;
            }
            for &i in &tr.boundary {
                stop.push(pos[rp[&i]]);
            }
        }
        self.mark("candidate_queue");
        let birth = self.public(n + 1, |i| f(i.div_ceil(64)));
        let cq = self.pq(ci, cd, birth, &c, n + 1, count, false);
        self.mark("result_queue");
        let birth = self.public(n + ef, |i| f(i.saturating_sub(ef)));
        let rq = self.pq(ri, rd, birth, &r, n + ef, n, true);
        self.mark("termination");
        for (x, v) in [(cq.id, src[0]), (cq.d, src[1])] {
            self.wire(x, v, &wirelist(count, |i| (i, i)));
        }
        self.bound(count, 23, 1, &[src[1]], |x| f(INF - 1) - x[0]);
        // A live result item at each expansion witnesses the loop guard.
        let at = self.ints(count, &stop);
        let ready = self.hint(count, |s, i| s.a(rq.avail, stop[i]));
        let bd = self.hint(count, |s, i| s.a(rq.d, stop[i]));
        let seq = self.seq(rq.len);
        self.lookup(
            &[seq, rq.avail, rq.d],
            &[at, ready, bd],
            rq.len,
            count,
            false,
            |_, i| stop[i],
        );
        let clk = self.public(count, |i| f(i * 64));
        self.bound(count, log(rq.len), 1, &[clk, ready], |x| x[0] - x[1]);
        self.bound(count, log(rq.len), 1, &[at, clk], |x| x[0] - x[1]);
        self.bound(count, 23, 1, &[bd], |x| f(INF - 1) - x[0]);
        self.bound(count, 23, 1, &[bd, src[1]], |x| x[0] - x[1]);
        // Bind the two public terminal heap entries (Appendix C) by membership
        // as well as the ordering checks of G.2.
        let key = self.section(rq.key, n, ef);
        let prev = self.shift(key, ef);
        let mid = self.public(ef, |i| f((i > 0) as usize));
        self.bound(ef, 44, 2, &[mid, prev, key], |x| x[0] * (x[1] - x[2]));
        self.value(rq.id, n + ef - 1, f(p.rmax.1));
        self.value(rq.d, n + ef - 1, f(p.rmax.0));
        let m = cq.len - count;
        let rest = self.section(cq.key, count, m);
        self.bound(m, 44, 1, &[rest], |x| x[0] - f(p.cmin.0 * N + p.cmin.1));
        let first = self.public(1, |_| f(p.cmin.0 * N + p.cmin.1));
        self.lookup(&[rest], &[first], m, 1, false, |s, _| {
            (0..m).find(|&j| s.a(rest, j) == s.a(first, 0)).unwrap()
        });
        let ids = self.public(p.ans.len(), |i| f(p.ans[i].0));
        self.wire(rq.id, ids, &wirelist(p.ans.len(), |i| (i + n, i)));
    }
    pub fn full(&mut self, g: Option<&Graph>, p: &Statement, tr: &Trace) {
        let h = self.key.height;
        let cnt = &p.counts;
        assert_eq!(h + 1, cnt.len());
        let upper = cnt[..h].iter().sum::<usize>() * 32;
        let bottom = cnt[h] * 64;
        self.mark("embedding");
        let t = self.distances(g, &p.q, tr, upper + bottom + 2, &p.ans);
        self.mark("upper");
        let mut ep = None;
        let mut row = 0;
        for (i, &n) in cnt.iter().enumerate() {
            let start = Instant::now();
            if i == h {
                self.mark("bottom");
            }
            let r = if self.pr { &tr.rows[row..row + n] } else { &[] };
            let (src, nb) = self.edges(g, &t, h - i, n, r);
            if let Some((v, j)) = ep {
                self.wire(v, src[0], &[(j, 0)])
            } else {
                self.value(src[0], 0, f(self.key.entry));
            }
            row += n;
            if i < h {
                self.greedy(src, nb, n);
                ep = Some((src[0], n - 1));
                self.elapsed("greedy_s", start);
            } else {
                self.base(&t, tr, src, nb, n, p);
                self.elapsed("best_first_s", start);
            }
        }
        self.mark("end");
        assert_eq!(self.pos, self.proof.len(), "extra proof bytes");
    }
}
