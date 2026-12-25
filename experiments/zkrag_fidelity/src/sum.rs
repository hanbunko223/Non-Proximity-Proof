// Masked sumcheck and zero-check. No inter-instance or opening aggregation.
// Variable order is low bit first. Smaller oracles are zero-extended on
// the low bits, so the last variable is always the masking coordinate.
use super::*;
use crate::pcs::*;
pub fn interp(v: &[F], r: F) -> F {
    let d = v.len() - 1;
    let mut a = F::ONE;
    let mut fact = vec![a];
    let mut den = vec![];
    for i in 0..=d {
        a *= r - f(i);
        den.push(r - f(i));
        if i > 0 {
            fact.push(fact[i - 1] * f(i))
        }
    }
    for i in 0..=d {
        den[i] *= fact[i] * fact[d - i];
        assert_ne!(den[i], F::ZERO);
    }
    den.iter_mut().batch_invert();
    a * (0..=d)
        .map(|i| {
            if (d - i) % 2 == 0 {
                v[i] * den[i]
            } else {
                -v[i] * den[i]
            }
        })
        .sum::<F>()
}
impl Session<'_> {
    pub fn sum(&mut self, name: &str, total: F, deg: usize, vs: &[V], rel: impl Fn(&[F]) -> F) {
        self.sums += 1;
        self.absorb(name.as_bytes());
        let n = vs.iter().map(|&v| self.size(v)).max().unwrap();
        let l = log(n);
        for &v in vs {
            self.absorb(&(v as u64).to_le_bytes());
        }
        let mut degree = vec![deg; l];
        degree[l - 1] = deg * (MASK + 1);
        assert!(degree[l - 1] <= DEG);
        let mut vals: Vec<Vec<F>> = Vec::new();
        let mut noise = vec![];
        let mut g = G1::identity();
        let blind = self.random();
        let mut gs = F::ZERO;
        if self.pr {
            for &v in vs {
                let x = &self.cols[v].a;
                let stride = n / x.len();
                let mut a = vec![F::ZERO; n];
                for (j, &y) in x.iter().enumerate() {
                    a[j * stride] = y
                }
                vals.push(a);
            }
            // Random mask g=sum_j g_j(X_j), with one full-degree polynomial per round.
            // Commit before mixing with the true sum via the Fiat-Shamir challenge.
            for (i, &d) in degree.iter().enumerate() {
                let a = self.randvec(d + 1);
                g += ms(&a, &self.key.power[MAX - l + i][..a.len()]);
                gs += (a[0] + a.iter().sum::<F>()) * f(n / 2);
                noise.push(a);
            }
            g += self.key.h * blind;
        }
        let gc = self.pt(g);
        let gs = self.field(gs);
        let alpha = self.coin();
        let mut target = alpha * total + gs;
        let mut r = Vec::new();
        let mut prev = F::ZERO;
        for j in 0..l {
            let m = n >> (j + 1);
            let mut round = vec![F::ZERO; degree[j] + 1];
            if self.pr {
                let mut w = vec![F::ZERO; vs.len()];
                for i in 0..m {
                    for (k, b) in round.iter_mut().enumerate() {
                        let x = f(k);
                        for (a, h) in vals.iter().enumerate() {
                            w[a] = h[2 * i] + (h[2 * i + 1] - h[2 * i]) * x;
                            if j + 1 == l && self.cols[vs[a]].comm.is_some() {
                                let o = l - log(self.size(vs[a]));
                                w[a] += eval(&self.cols[vs[a]].mask, x)
                                    * r[..o].iter().map(|y: &F| F::ONE - y).product::<F>();
                            }
                        }
                        *b += rel(&w)
                    }
                }
                let other = noise[j + 1..]
                    .iter()
                    .map(|v| v[0] + v.iter().sum::<F>())
                    .sum::<F>()
                    * f(m / 2);
                for (k, x) in round.iter_mut().enumerate() {
                    *x = alpha * *x + f(m) * (prev + eval(&noise[j], f(k))) + other;
                }
            }
            for x in &mut round {
                *x = self.field(*x);
            }
            assert_eq!(round[0] + round[1], target, "{name}, round {j}");
            let x = self.coin();
            r.push(x);
            target = interp(&round, x);
            if self.pr {
                prev += eval(&noise[j], x);
                for a in &mut vals {
                    fold(a, x)
                }
            }
        }
        let mut seen = Vec::<(V, F)>::new();
        let mut e = vec![];
        for &v in vs {
            let z = if let Some((_, w)) = seen.iter().find(|t| t.0 == v) {
                *w
            } else {
                let o = l - log(self.size(v));
                let val = self.open(v, &r[o..]) * r[..o].iter().map(|x| F::ONE - x).product::<F>();
                seen.push((v, val));
                val
            };
            e.push(z);
        }
        let gy = target - alpha * rel(&e);
        let mut qs = vec![];
        if self.pr {
            assert_eq!(gy, prev, "{name} terminal");
            for i in 0..l {
                let b = quotient(&noise[i], r[i]);
                qs.push(ms(&b, &self.key.power[MAX - l + i][..b.len()]))
            }
        }
        self.reveal(gc, blind, &r, gy, &qs);
    }
    pub fn zero(&mut self, name: &str, deg: usize, vs: &[V], fun: impl Fn(&[F]) -> F) {
        let n = self.size(vs[0]);
        assert!(vs.iter().all(|&v| self.size(v) == n));
        let r = self.coins(log(n));
        let w = eqv(&r);
        let p = self.public(n, |i| w[i]);
        let mut a = vs.to_vec();
        a.push(p);
        self.sum(name, F::ZERO, deg + 1, &a, |x| {
            fun(&x[..vs.len()]) * x[vs.len()]
        });
    }
    pub fn bit(&mut self, v: V) {
        self.zero("bit", 2, &[v], |x| x[0] * (x[0] - F::ONE))
    }
    pub fn value(&mut self, v: V, i: usize, b: F) {
        let t = self.public(self.size(v), |j| f((i == j) as usize));
        self.sum("boundary", b, 2, &[v, t], |x| x[0] * x[1])
    }
    // Verify public wiring without opening any private endpoint.
    pub fn wire(&mut self, v: V, y: V, m: &[(usize, usize)]) {
        assert!(!m.is_empty());
        let r = self.coins(log(m.len()));
        let w = eqv(&r);
        let mut a = vec![F::ZERO; self.size(v)];
        let mut b = vec![F::ZERO; self.size(y)];
        for (&(i, j), t) in m.iter().zip(w) {
            a[i] += t;
            b[j] += t;
        }
        let x = self.public(a.len(), |i| a[i]);
        let z = self.public(b.len(), |i| b[i]);
        self.sum("linear wiring", F::ZERO, 2, &[v, x, y, z], |x| {
            x[0] * x[1] - x[2] * x[3]
        });
    }
    pub fn section(&mut self, v: V, offset: usize, n: usize) -> V {
        let y = self.hint(n, |a, i| a.a(v, i + offset));
        self.wire(v, y, &(0..n).map(|i| (i + offset, i)).collect::<Vec<_>>());
        y
    }
    pub fn shift(&mut self, v: V, n: usize) -> V {
        let y = self.hint(n, |a, i| a.a(v, (i + n - 1) % n));
        let idx = self.public(n, |i| f((i + n - 1) % n));
        let seq = self.seq(n);
        self.lookup(&[seq, v], &[idx, y], n, n, true, |_, i| (i + n - 1) % n);
        y
    }
    pub fn gate(
        &mut self,
        n: usize,
        label: &str,
        degree: usize,
        vs: &[V],
        fun: impl Fn(&[F]) -> F,
    ) {
        let active = self.one(n);
        let mut args = vs.to_vec();
        args.push(active);
        self.zero(label, degree + 1, &args, |x| {
            x[vs.len()] * fun(&x[..vs.len()])
        })
    }
    pub fn derive(
        &mut self,
        n: usize,
        label: &str,
        d: usize,
        vs: &[V],
        fun: impl Fn(&[F]) -> F,
    ) -> V {
        let y = self.hint(n, |s, i| {
            fun(&vs.iter().map(|&v| s.a(v, i)).collect::<Vec<_>>())
        });
        let active = self.one(n);
        let mut q = vs.to_vec();
        q.extend([active, y]);
        self.zero(label, d + 1, &q, |x| {
            x[vs.len() + 1] - x[vs.len()] * fun(&x[..vs.len()])
        });
        y
    }
}
