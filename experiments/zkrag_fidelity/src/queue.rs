// Section 4.2 and Appendix F. The priority check uses the largest deletion
// in each insertion's lifetime, with a monotone stack of deletion indices.
use super::*;
use crate::pcs::*;
pub fn choose(b: F, x: F, y: F) -> F {
    y + b * (x - y)
}
const LARGE: usize = 1 << 44;
pub struct Queue {
    pub id: V,
    pub d: V,
    pub key: V,
    pub avail: V,
    pub len: usize,
}
#[derive(Default)]
struct Stack {
    prev: Vec<usize>,
    next: Vec<usize>,
    cur: Vec<usize>,
    top: Vec<usize>,
    op: Vec<usize>,
    after: Vec<usize>,
}
impl Session<'_> {
    fn build_stack(&self, x: V, k: usize) -> Stack {
        let mut h = Stack::default();
        h.prev = vec![0; k + 1];
        h.next = vec![0; k + 1];
        h.next[0] = k + 1;
        let mut stack = vec![0];
        let mut j = 1;
        loop {
            let last = *stack.last().unwrap();
            if j == k + 1 && last == 0 {
                break;
            }
            h.cur.push(j);
            h.top.push(last);
            if j <= k && (last == 0 || self.num(x, last - 1) >= self.num(x, j - 1)) {
                h.prev[j] = last;
                stack.push(j);
                h.op.push(1);
                j += 1;
            } else {
                h.next[last] = j;
                stack.pop();
                h.op.push(0);
            }
            h.after.push(*stack.last().unwrap());
        }
        assert_eq!(h.cur.len(), 2 * k);
        h
    }
    fn stack(&mut self, x: V, k: usize) -> ([V; 4], Stack) {
        let t = Instant::now();
        let h = if self.pr {
            self.build_stack(x, k)
        } else {
            Stack::default()
        };
        let n = 2 * k;
        let prev = self.ints(k + 1, &h.prev);
        let next = self.ints(k + 1, &h.next);
        self.value(prev, 0, F::ZERO);
        self.value(next, 0, f(k + 1));
        let cu = self.ints(n, &h.cur);
        let top = self.ints(n, &h.top);
        let push = self.ints(n, &h.op);
        let after = self.ints(n, &h.after);
        self.bit(push);
        let active = self.one(n);
        self.sum("push count", f(k), 2, &[push, active], |x| x[0] * x[1]);
        self.value(cu, 0, F::ONE);
        self.value(top, 0, F::ZERO);
        self.value(after, n - 1, F::ZERO);
        let mid = self.public(n, |i| f((i > 0) as usize));
        let pcu = self.shift(cu, n);
        let ppush = self.shift(push, n);
        let pa = self.shift(after, n);
        self.zero("stack cursor", 2, &[mid, cu, pcu, ppush], |x| {
            x[0] * (x[1] - x[2] - x[3])
        });
        self.zero("stack continuity", 2, &[mid, top, pa], |x| {
            x[0] * (x[1] - x[2])
        });
        let full = self.hint(k + 2, |s, i| {
            if i == 0 || i > k {
                f(LARGE)
            } else {
                s.a(x, i - 1)
            }
        });
        self.wire(x, full, &(0..k).map(|i| (i, i + 1)).collect::<Vec<_>>());
        self.value(full, 0, f(LARGE));
        self.value(full, k + 1, f(LARGE));
        let seq = self.seq(k + 2);
        let ck = self.hint(n, |s, i| s.a(full, h.cur[i]));
        let tk = self.hint(n, |s, i| s.a(full, h.top[i]));
        self.lookup(&[seq, full], &[cu, ck], k + 2, n, false, |_, i| h.cur[i]);
        self.lookup(&[seq, full], &[top, tk], k + 2, n, false, |_, i| h.top[i]);
        self.bound(n, 45, 2, &[push, tk, ck], |x| {
            choose(x[0], x[1] - x[2], x[2] - x[1] - F::ONE)
        });
        let idx = self.derive(n, "stack operation", 2, &[push, cu, top], |x| {
            choose(x[0], x[1], x[2]) - F::ONE
        });
        let l = self.hint(n, |s, i| s.a(prev, s.num(idx, i) + 1));
        let r = self.hint(n, |s, i| s.a(next, s.num(idx, i) + 1));
        let s1 = self.seq(k);
        let a = self.section(prev, 1, k);
        let b = self.section(next, 1, k);
        self.lookup(&[s1, a, b], &[idx, l, r], k, n, false, |s, i| s.num(idx, i));
        self.gate(n, "stack push", 2, &[push, top, l], |x| {
            x[0] * (x[1] - x[2])
        });
        self.gate(n, "stack pop", 2, &[push, cu, r], |x| {
            (F::ONE - x[0]) * (x[1] - x[2])
        });
        self.gate(n, "stack after", 2, &[after, push, cu, l], |x| {
            x[0] - choose(x[1], x[2], x[3])
        });
        let with0 = self.hint(k + 1, |s, i| if i == 0 { F::ZERO } else { s.a(x, i - 1) });
        self.wire(x, with0, &(0..k).map(|i| (i, i + 1)).collect::<Vec<_>>());
        self.value(with0, 0, F::ZERO);
        self.elapsed("stack_s", t);
        ([self.seq(k + 1), with0, prev, next], h)
    }
    pub fn pq(
        &mut self,
        id: V,
        d: V,
        birth: V,
        order: &[usize],
        m: usize,
        k: usize,
        rev: bool,
    ) -> Queue {
        let t = Instant::now();
        assert!(0 < k && k < m);
        let ord = self.ints(m, order);
        let from = |s: &mut Self, v: V| s.hint(m, |s, i| s.a(v, order[i]));
        let v = from(self, id);
        let score = from(self, d);
        let b = from(self, birth);
        let at = if rev {
            self.public(m, |i| f((i + 1).saturating_sub(m - k)))
        } else {
            birth
        };
        let avail = from(self, at);
        let seq = self.seq(m);
        self.lookup(
            &[seq, id, d, birth, at],
            &[ord, v, score, b, avail],
            m,
            m,
            true,
            |_, i| order[i],
        );
        let key = self.derive(m, "queue key", 1, &[score, v], |x| {
            let z = x[0] * f(N) + x[1];
            if rev {
                f(INF * N) - z
            } else {
                z
            }
        });
        let death = self.public(m, |i| f(i.min(k)));
        self.bound(m, log(k + 1), 1, &[death, b], |x| x[0] - x[1]);
        let del = self.section(key, 0, k);
        let (table, h) = self.stack(del, k);
        let has = self.hint(m, |s, i| f((s.num(b, i) < i.min(k)) as usize));
        self.bit(has);
        self.gate(m, "empty lifetime", 2, &[has, b, death], |x| {
            (F::ONE - x[0]) * (x[1] - x[2])
        });
        let ptr = self.hint(m, |s, i| {
            if s.num(has, i) == 0 {
                return F::ZERO;
            }
            let mut j = i.min(k);
            while h.prev[j] > s.num(b, i) {
                j = h.prev[j]
            }
            f(j)
        });
        self.gate(m, "empty pointer", 2, &[has, ptr], |x| {
            (F::ONE - x[0]) * x[1]
        });
        let fetch = |s: &mut Self, j| s.hint(m, |s, i| s.a(table[j], s.num(ptr, i)));
        let maxlb = fetch(self, 1);
        let left = fetch(self, 2);
        let right = fetch(self, 3);
        self.lookup(
            &table,
            &[ptr, maxlb, left, right],
            k + 1,
            m,
            false,
            |s, i| s.num(ptr, i),
        );
        self.bound(m, 44, 1, &[key, maxlb], |x| x[0] - x[1]);
        self.bound(m, log(k + 2), 2, &[has, ptr, b], |x| {
            x[0] * (x[1] - x[2] - F::ONE)
        });
        self.bound(m, log(k + 2), 1, &[death, ptr], |x| x[0] - x[1]);
        self.bound(m, log(k + 2), 1, &[b, left], |x| x[0] - x[1]);
        self.bound(m, log(k + 2), 1, &[right, death], |x| x[0] - x[1] - F::ONE);
        self.elapsed("pq_s", t);
        Queue {
            id: v,
            d: score,
            key,
            avail,
            len: m,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Only small private PST oracles are used. No database or lookup cache is
    // needed. Retain the public prefix of the PST basis in evidence for replay.
    fn integration_keys() -> Keys {
        let mut key = Keys::load("evidence", false);
        let mut buf = BufReader::new(File::open("evidence/test-bases.pst").unwrap());
        let pst = (0..=12)
            .map(|j| {
                (0..(1 << j))
                    .map(|_| P::read_raw_unchecked(&mut buf))
                    .collect()
            })
            .collect();
        key.sk = Some(Secret {
            pst,
            masks: vec![],
            // lookup into a million-row committed table is unnecessary for PQCheck.
            file: File::open("evidence/test-bases.pst").unwrap(),
        });
        key
    }

    fn check(session: &mut Session, order: &[usize]) {
        // All four candidates are available at the start. The third and
        // fourth candidates have a tie. A smaller ID must win under that tie.
        let ids = session.ints(4, &[4, 2, 1, 3]);
        let d = session.ints(4, &[8, 2, 5, 5]);
        let birth = session.public(4, |_| F::ZERO);
        session.pq(ids, d, birth, order, 4, 3, false);
    }

    #[test]
    fn proof_of_correct_heap_order() {
        let keys = integration_keys();
        let mut prover = Session::new(&keys, b"candidate-heap", None);
        check(&mut prover, &[1, 2, 3, 0]);
        let mut verifier = Session::new(&keys, b"candidate-heap", Some(prover.proof));
        check(&mut verifier, &[]);
        assert_eq!(verifier.pos, verifier.proof.len());
    }

    #[test]
    fn invalid_heap_order() {
        let keys = integration_keys();
        for order in [[0, 1, 2, 3], [1, 3, 2, 0], [1, 2, 2, 0]] {
            let failure = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let mut session = Session::new(&keys, b"candidate-heap", None);
                check(&mut session, &order);
            }));
            assert!(failure.is_err(), "invalid sequence passed {order:?}");
        }
    }

    #[test]
    fn previous_and_next_blockers_match_naive_scan() {
        let keys = integration_keys();
        let mut sess = Session::new(&keys, b"nearest-greater", None);
        for n in [1, 2, 3, 4, 16, 27, 45] {
            let v: Vec<_> = (0..n).map(|i| ((i + 2) * (i + 5) * 7) % 17).collect();
            let x = sess.public(n, |i| f(v[i]));
            let h = sess.build_stack(x, n);
            for i in 0..n {
                let prev = (0..i).rev().find(|&j| v[j] >= v[i]).map_or(0, |j| j + 1);
                let next = (i + 1..n).find(|&j| v[j] > v[i]).map_or(n + 1, |j| j + 1);
                assert_eq!((h.prev[i + 1], h.next[i + 1]), (prev, next));
            }
        }
    }
}
