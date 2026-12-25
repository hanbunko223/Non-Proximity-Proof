//! All equations share one linear opening, including the two precommitments,
//! projected digit authentication, coverage and five logarithmic derivatives.
use super::*;
use gates::{Cubic, Quad, Trace, Transcript, final_value};
use moment::*;
use seed::Probe;
type Rel = CommittedRelation<E>;

pub struct Claims<'a> {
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
    Addr,
    Diff,
    T,
    Lo,
    LoT,
    LoR,
}
use Factor::*;
const TERMS: usize = 8;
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
    fn form(&mut self, a: &gates::Form, k: Factor, z: E) {
        for &(off, c) in &a.terms {
            self.add(off, k, z * c);
        }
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
}

fn geom(v: &[E], u: &[E], mut r: E) -> E {
    let mut a = E::ONE;
    for i in (0..LG).rev() {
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
            span,
        ] = std::array::from_fn(|_| sample(ch));
        let lambdas: [E; 5] = std::array::from_fn(|_| sample(ch));
        let [p, q] = c.gates;
        let [cp, qp] = c.paths;
        let [probe, post] = c.early;
        let x = &cp.path;
        let y = &qp.path;
        let cr = c.cubic;
        let co = c.quad;
        let lk = c.lookup;
        let hi = eq(&y[..5]);
        let lo = &y[5..];
        let mut target = ca * p.terminal[1]
            + ct * p.total
            + cm * (cp.last - final_value(&p.terminal, Some(cr.nu)))
            + qa * q.terminal[0]
            + qb * q.terminal[1]
            + qt * (q.total - co.exc * F::new(c.h as u64) - co.dy * p.terminal[0])
            + qm * (qp.last - final_value(&q.terminal, None))
            + rs0 * probe.rhs
            + rs1 * post.rhs
            + ipa * auth.1
            + cover * F::new(N as u64);
        let mut aux = E::zero_vec(1024);
        add_ext(&mut aux, AUX, -qt * co.dy * at(x, SITES));
        add_ext(&mut aux, AUX + 3, ca * at(x, SITES + 1));
        add_ext(&mut aux, Q_PAD, qa * at(y, QSIZE - 2));
        add_ext(&mut aux, Q_PAD + 3, qb * at(y, QSIZE - 1));
        mask(&mut aux, x, C_MASK, 4, ct, cm);
        mask(&mut aux, y, Q_MASK, 3, qt, qm);
        let mut small = vec![(AUX, aux)];
        let mut z = auth.0;
        let low = eq(&x[9..]);
        z.par_iter_mut().for_each(|v| *v *= ipa);
        z[..artemis::CELLS]
            .par_chunks_mut(4096)
            .enumerate()
            .for_each(|(j, col)| {
                let c = ca * base(j / 8) * F::new(1 << (8 * (j % 8)));
                for (a, &b) in col.iter_mut().zip(&low) {
                    *a += c * b;
                }
            });
        small.push((Z, z));
        let mut a = Plan([[E::ZERO; TERMS]; SIZE / K]);
        for (i, &lambda) in lambdas.iter().enumerate() {
            let start = if i < 2 {
                HIST + i * TABLE
            } else {
                FREQ + OFF[i - 2]
            };
            let mut inv = lk.table_inv(c.table, i);
            for x in &mut inv {
                *x *= -lambda;
            }
            small.push((start, inv));
        }
        for i in 0..SLOTS {
            a.span(INV + 3 * i * K, One, lambdas[typ(i)]);
        }
        a.form(&gates::usum(), R, ct * cr.nu);
        a.add(V, R, ct);
        let sumt = (0..LG)
            .fold((E::ONE, co.t), |(v, b), _| (v * (E::ONE + b), b.square()))
            .0;
        for (k, g) in co.program(lk, x[0]).iter().enumerate() {
            let (bb, bs) = match g.mode {
                gates::Mode::Local => (LoT, geom(lo, &[], co.t)),
                gates::Mode::Count => (Lo, E::ONE),
                gates::Mode::Virtual => (LoR, geom(lo, &[], cr.r)),
            };
            let left = qa * hi[k];
            let right = qb * hi[k] * g.mul;
            a.form(&g.a, Lo, left);
            a.form(&g.b, bb, right);
            target -= left * g.a.c + right * bs * g.b.c;
            if let gates::Mode::Local = g.mode {
                a.form(&g.c, T, qt * g.mul);
                target -= qt * g.mul * sumt * g.c.c;
            }
        }
        // 2A - m + n - z = twice the cumulative number of database rows
        // BEFORE this record. Validate its initial value and all differences.
        a.add(0, One, cover);
        a.add(HI, Diff, link * F::new(2048));
        a.add(LO, Diff, link.double());
        a.add(0, Diff, link);
        a.add(LEN, Diff, link);
        a.add(BOX, Diff, -link);
        a.add(0, Addr, -link.double());
        // B-A must equal the virtual length even for inactive padding.
        for (i, f) in [(0, -span), (STRIDE, span)] {
            a.add(HI + i, Addr, f * F::new(1024));
            a.add(LO + i, Addr, f);
        }
        a.add(LEN, Addr, -span);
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
        }
    }
    pub fn dense(&self) -> Vec<E> {
        let lo = eq(&self.q);
        let scaled = |v: Vec<E>| v.iter().zip(&lo).map(|(&a, &b)| a * b).collect::<Vec<_>>();
        let factors = [
            vec![E::ONE; K],
            powers(self.r, K),
            powers(self.f, K),
            jumps(self.f),
            powers(self.t, K),
            lo.clone(),
            scaled(powers(self.t, K)),
            scaled(powers(self.r, K)),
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
        let (front, v) = x.split_at(LOG - LG);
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
            g(self.f),
            jump(self.f, g(self.f), &[]),
            g(self.t),
            h(E::ONE),
            h(self.t),
            h(self.r),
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
        let (k, lane) = if v[LG - 5..].iter().all(|&b| b == E::ZERO || b == E::ONE) {
            (
                5,
                v[LG - 5..]
                    .iter()
                    .fold(0usize, |a, &b| 2 * a + usize::from(b == E::ONE)),
            )
        } else {
            (0, 0)
        };
        let lo = eq(&v[..LG - k]);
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

fn jumps(f: E) -> Vec<E> {
    let mut j = powers(f, K);
    for i in 0..K - 1 {
        j[i] = j[i] - j[i + 1];
    }
    j
}
