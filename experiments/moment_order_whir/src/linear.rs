//! All equations share one linear opening, including the two precommitments,
//! projected digit authentication, coverage and five logarithmic derivatives.
use super::*;
use gates::{Cubic, Quad, Trace, Transcript, final_value};
use moment::*;
use seed::Probe;
type Rel = CommittedRelation<E>;

pub struct Claims<'a> {
    #[cfg(feature = "compact")]
    pub product: (&'a packed::Check, &'a Transcript, &'a Trace),
    pub h: usize,
    pub cubic: &'a Cubic,
    pub quad: &'a Quad,
    pub lookup: &'a Lookup,
    pub table: &'a Table,
    pub gates: &'a [Transcript; 2],
    pub paths: &'a [Trace; 2],
    pub early: &'a [Probe; 2],
}

// Columns with common factors across all K slots. Each logical relation
// emits the same coefficient program for the prover and the verifier.
#[repr(usize)]
#[derive(Clone, Copy)]
enum Factor {
    One,
    R,
    Jump,
    Addr,
    Diff,
    T,
    Lo,
    LoT,
    LoJump,
    LookupWeight,
}
use Factor::*;
const TERMS: usize = 10;
struct Plan([[E; TERMS]; SIZE / K]);
impl Plan {
    fn add(&mut self, id: usize, k: Factor, z: E) {
        assert_eq!(id % K, 0);
        self.0[id / K][k as usize] += z;
    }
    fn span(&mut self, id: usize, k: Factor, z: E) {
        for i in 0..3 {
            self.add(id + i * K, k, z * base(i));
        }
    }
    fn u(&mut self, k: Factor, z: E) {
        self.add(K, k, z);
        self.add(2 * K, k, z * F::new(1 << 11));
        self.add(3 * K, k, z * F::new(1 << 22));
        self.add(EX, k, -z * F::new(SHIFT));
    }
}

pub struct Linear {
    pub target: E,
    plan: Plan,
    probes: [Probe; 2],
    scales: [E; 2],
    small: Vec<(usize, Vec<E>)>,
    q: Vec<E>,
    r: E,
    f: E,
    t: E,
    #[cfg(not(feature = "compact"))]
    s: E,
    #[cfg(feature = "compact")]
    grouped: Vec<E>,
}

fn geom(v: &[E], u: &[E], mut r: E) -> E {
    let mut a = E::ONE;
    for i in (0..LGK).rev() {
        let mut x = E::ONE - v[i];
        let mut y = v[i] * r;
        if !u.is_empty() {
            x *= E::ONE - u[i];
            y *= u[i];
        }
        a *= x + y;
        r = r.square();
    }
    a
}

fn add_ext(a: &mut [E], offset: usize, t: E) {
    for i in 0..3 {
        a[offset + i - AUX] += t * base(i);
    }
}
fn mask(a: &mut [E], path: &[E], offset: usize, width: usize, l: E, m: E) {
    let z = l * F::new(1 << (path.len() - 1));
    for (j, &r) in path.iter().enumerate() {
        let mut t = m;
        for i in 0..width {
            add_ext(
                a,
                offset + 3 * (width * j + i),
                if i == 0 { z.double() } else { z } + t,
            );
            t *= r;
        }
    }
}
fn add_slice(a: &mut [E], offset: usize, vals: &[E], scale: E) {
    a[offset..offset + vals.len()]
        .par_iter_mut()
        .zip(vals)
        .for_each(|(x, &y)| *x += scale * y);
}
impl Linear {
    pub fn new(ch: &mut Ch, c: Claims, auth: (Vec<E>, E)) -> Self {
        // All coefficients are drawn after both application transcripts.
        let [
            ca,
            ct,
            cm,
            qa,
            qb,
            qt,
            qm,
            rs0,
            rs1,
            ipa,
            cover,
            link,
            stepaddr,
        ] = std::array::from_fn(|_| sample(ch));
        #[cfg(not(feature = "compact"))]
        let lambdas: [E; 5] = std::array::from_fn(|_| sample(ch));
        #[cfg(feature = "compact")]
        let (check, product, trace) = c.product;
        #[cfg(feature = "compact")]
        let [bt, bm] = std::array::from_fn(|_| sample(ch));
        #[cfg(feature = "compact")]
        let beta: [E; packed::WIRES] = std::array::from_fn(|_| sample(ch));
        #[cfg(feature = "compact")]
        let active = E::ONE - trace.path[0];
        let [p, q] = c.gates;
        let [cp, qp] = c.paths;
        let [probe, post] = c.early;
        let x = &cp.path;
        let y = &qp.path;
        let cr = c.cubic;
        let co = c.quad;
        let lk = c.lookup;
        let (classes, lo) = y.split_at(QLOG - LGK);
        let hi = eq(classes);
        let shift = co.t.exp_u64(K as u64);
        let boolbias = hi[0] * geom(lo, &[], co.t);
        let qbias = co.exc * F::new(c.h as u64) + co.dy * p.terminal[0];
        #[cfg(not(feature = "compact"))]
        let (invbias, qbias, grouped_target) = {
            let invsum = (0..LGK)
                .fold((E::ONE, co.s), |(v, p), _| (v * (E::ONE + p), p.square()))
                .0;
            let invbias = (0..SLOTS)
                .map(|k| hi[5 + k] * co.inv[k] * lk.pole[typ(k)])
                .sum::<E>()
                * geom(lo, &[], co.s);
            (
                invbias,
                qbias + co.inv.iter().copied().sum::<E>() * invsum,
                E::ZERO,
            )
        };
        #[cfg(feature = "compact")]
        let (invbias, grouped_target) = {
            // Bind the masked sum, its terminal mask and each individual wire.
            let terminal = beta
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let bias = if i < SLOTS {
                        lk.pole[typ(i)] * active
                    } else {
                        E::ZERO
                    };
                    b * (product.terminal[i] - bias)
                })
                .sum::<E>();
            let target = bt * (product.total - check.bias())
                + bm * (trace.last - check.terminal(&product.terminal, &trace.path))
                + terminal;
            (E::ZERO, target)
        };
        let target = ca * p.terminal[1]
            + ct * p.total
            + cm * (cp.last - final_value(&p.terminal, Some(cr.nu)))
            + qa * (q.terminal[0] + hi[2])
            + qb * (q.terminal[1] + boolbias - invbias)
            + qt * (q.total - qbias)
            + qm * (qp.last - final_value(&q.terminal, None))
            + rs0 * probe.rhs
            + rs1 * post.rhs
            + ipa * auth.1
            + cover * F::new(N as u64)
            + grouped_target;

        let mut a = E::zero_vec(1024);
        add_ext(&mut a, AUX, -qt * co.dy * at(x, N));
        add_ext(&mut a, AUX + 3, ca * at(x, N + 1));
        add_ext(&mut a, Q_PAD, qa * at(y, QSIZE - 2));
        add_ext(&mut a, Q_PAD + 3, qb * at(y, QSIZE - 1));
        mask(&mut a, x, C_MASK, 4, ct, cm);
        mask(&mut a, y, Q_MASK, 3, qt, qm);

        let mut small = vec![(AUX, a)];
        // 24 partial contractions. One column is shared between the
        // Ristretto consistency relation and the terminal gap equation.
        let mut z = auth.0;
        let low = eq(&x[8..]);
        z.par_iter_mut().for_each(|v| *v *= ipa);
        z[..artemis::CELLS]
            .par_chunks_mut(4096)
            .enumerate()
            .for_each(|(k, row)| {
                let weight = ca * base(k / 8) * F::new(1 << (8 * (k % 8)));
                for (a, &b) in row.iter_mut().zip(&low) {
                    *a += weight * b;
                }
            });
        assert_eq!(Z + artemis::CELLS, SECRET);
        small.push((Z, z));
        #[cfg(feature = "compact")]
        let lambdas = {
            // The mask helpers index their local scratch vector relative to AUX.
            let mut blind = E::zero_vec(packed::END - packed::PAD);
            for (i, &b) in beta.iter().enumerate() {
                add_ext(&mut blind, AUX + 3 * i, b * at(&trace.path, K + i));
            }
            mask(
                &mut blind,
                &trace.path,
                AUX + 3 * packed::WIRES,
                packed::NC,
                bt,
                bm,
            );
            small.push((packed::PAD, blind));
            check.lambda.map(|l| -bt * l)
        };
        for (k, &lambda) in lambdas.iter().enumerate() {
            let start = if k < 2 {
                HIST + TABLE * k
            } else {
                FREQ + OFF[k - 2]
            };
            let mut inv = lk.table_inv(c.table, k);
            for x in &mut inv {
                *x *= -lambda;
            }
            small.push((start, inv));
        }
        let mut a = Plan([[E::ZERO; TERMS]; SIZE / K]);
        // Exception Booleanity, U^2 = (m-1)V + slack, and exception budget.
        a.add(EX, Lo, qa * (hi[0] + hi[3]));
        a.add(EX, LoT, qb * hi[0]);
        a.u(Lo, qa * hi[1]);
        a.u(LoT, qb * hi[1] * shift);
        a.u(R, ct * cr.nu);
        a.add(V, R, ct);
        a.add(V, LoT, -qb * hi[2] * shift);
        a.add(0, Lo, qa * hi[2] + qb * hi[3] * co.exc);
        for k in 0..4 {
            a.add((4 + k) * K, T, qt * shift * F::new(1 << (12 * k)));
        }
        // Endpoints, total length and terminal prefix weight.
        a.add(0, One, cover);
        a.add(0, Addr, -link);
        a.add(HI, Diff, link * F::new(TABLE as u64));
        a.add(LO, Diff, link);
        a.span(EQ, Lo, qa * hi[4]);
        a.span(LL, LoJump, qb * hi[4] * co.dy);
        a.span(LT, Jump, -qt * co.dy);
        // Lookup denominators, reciprocal wires and five typed sums.
        for k in 0..SLOTS {
            #[cfg(not(feature = "compact"))]
            let z = -qb * hi[5 + k] * co.inv[k];
            #[cfg(feature = "compact")]
            let z = -beta[k] * active;
            if k < 2 {
                a.add(HI + k * K, LookupWeight, z);
                a.span(if k == 0 { LT } else { LL }, LookupWeight, z * lk.alpha);
                if k == 0 {
                    a.span(EQ, LookupWeight, z * lk.alpha.square());
                }
            } else {
                a.add((k - 2) * K, LookupWeight, z);
            }
            #[cfg(not(feature = "compact"))]
            {
                a.span(INV + k * 3 * K, Lo, qa * hi[5 + k]);
                a.span(INV + k * 3 * K, One, lambdas[typ(k)]);
            }
        }
        #[cfg(feature = "compact")]
        for g in 0..packed::GROUPS {
            a.span(INV + g * 3 * K, LookupWeight, beta[SLOTS + g] * active);
        }
        Self {
            target,
            plan: a,
            probes: c.early.clone(),
            scales: [rs0, rs1],
            small,
            q: lo.to_vec(),
            r: cr.r,
            f: stepaddr,
            t: co.t,
            #[cfg(not(feature = "compact"))]
            s: co.s,
            #[cfg(feature = "compact")]
            grouped: trace.path[1..].to_vec(),
        }
    }
    pub fn dense(&self) -> Vec<E> {
        let lo = eq(&self.q);
        let scaled = |v: Vec<E>| v.iter().zip(&lo).map(|(&a, &b)| a * b).collect::<Vec<_>>();
        let factors = [
            vec![E::ONE; K],
            powers(self.r, K),
            jumps(self.r),
            powers(self.f, K),
            jumps(self.f),
            powers(self.t, K),
            lo.clone(),
            scaled(powers(self.t, K)),
            scaled(jumps(self.r)),
            #[cfg(not(feature = "compact"))]
            scaled(powers(self.s, K)),
            #[cfg(feature = "compact")]
            eq(&self.grouped),
        ];
        let mut a = E::zero_vec(SIZE);
        a.par_chunks_mut(K).enumerate().for_each(|(plane, row)| {
            for (&z, v) in self.plan.0[plane].iter().zip(&factors) {
                if z != E::ZERO {
                    for (x, &y) in row.iter_mut().zip(v) {
                        *x += z * y;
                    }
                }
            }
        });
        for (start, v) in &self.small {
            add_slice(&mut a, *start, v, E::ONE);
        }
        let ((data, pad), (late, tail)) =
            rayon::join(|| self.probes[0].dense(), || self.probes[1].dense());
        let [rs0, rs1] = self.scales;
        add_slice(&mut a, 0, &data[..FREQ + CSIZE], rs0);
        add_slice(&mut a, AUX, &data[FREQ + CSIZE..], rs0);
        add_slice(&mut a, SALT, &pad, rs0);
        add_slice(&mut a, HI, &late, rs1);
        add_slice(&mut a, TAIL, &tail, rs1);
        a
    }
    pub fn at(&self, x: &[E]) -> E {
        assert_eq!(x.len(), LOG);
        let (front, v) = x.split_at(LOG - LGK);
        let hi = eq(front);
        let q = &self.q;
        let g = |p| geom(v, &[], p);
        let h = |p| geom(v, q, p);
        let jump = |p: E, z: E, u: &[E]| {
            (E::ONE - p) * z
                + p.exp_u64(K as u64)
                    * at(v, K - 1)
                    * if u.is_empty() { E::ONE } else { at(u, K - 1) }
        };
        let factors = [
            E::ONE,
            g(self.r),
            jump(self.r, g(self.r), &[]),
            g(self.f),
            jump(self.f, g(self.f), &[]),
            g(self.t),
            h(E::ONE),
            h(self.t),
            jump(self.r, h(self.r), q),
            #[cfg(not(feature = "compact"))]
            h(self.s),
            #[cfg(feature = "compact")]
            geom(v, &self.grouped, E::ONE),
        ];
        let mut result = self
            .plan
            .0
            .iter()
            .zip(&hi)
            .map(|(row, &z)| z * row.iter().zip(factors).map(|(&a, b)| a * b).sum::<E>())
            .sum::<E>();
        // At WHIR's terminal cube the last five coordinates are Boolean.
        // Only one lane per stripe survives. Keep a general fallback for
        // differential tests and alternate fold schedules.
        let (k, lane) = if v[LGK - 5..].iter().all(|&b| b == E::ZERO || b == E::ONE) {
            (
                5,
                v[LGK - 5..]
                    .iter()
                    .fold(0usize, |a, &b| 2 * a + usize::from(b == E::ONE)),
            )
        } else {
            (0, 0)
        };
        let lo = eq(&v[..LGK - k]);
        let step = 1 << k;
        for &(start, ref w) in &self.small {
            // Every small section starts on a stripe boundary. The six
            // projection masks at the very end can occupy a partial stripe.
            assert_eq!(start % step, 0);
            let mut sum = E::ZERO;
            for j in (lane..w.len()).step_by(step) {
                let i = start + j;
                sum += hi[i / K] * lo[(i % K) >> k] * w[j];
            }
            result += sum;
        }
        for (p, t) in self.probes.iter().zip(self.scales) {
            result += p.at(x) * t;
        }
        result
    }
    pub fn verifier(self, dense: bool) -> Rel {
        if dense {
            return relation(self.dense(), self.target);
        }
        let mut r = Rel::empty();
        r.target = self.target;
        let eval = Evaluator(std::sync::Arc::new(move |p| self.at(p)));
        r.source.constraints.push(SourceConstraint {
            term: SourceTerm::Deferred {
                arity: LOG,
                bound: vec![],
                eval,
            },
            coeff: E::ONE,
        });
        r
    }
    pub fn prover(self, w: &[F]) -> Rel {
        let a = self.dense();
        assert_eq!(
            a.par_iter().zip(w).map(|(&x, &y)| x * y).sum::<E>(),
            self.target
        );
        relation(a, self.target)
    }
}
