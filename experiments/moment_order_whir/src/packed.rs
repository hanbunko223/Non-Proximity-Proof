//! Five typed reciprocal sums, with one committed inverse product per group
//! of five reads. See COMPACT.md for the algebra and the masking argument.
use super::*;
use crate::gates::{Trace, Transcript, mask, next, poly, sum};
use crate::moment::*;
use p3_field::Field;

pub const GROUPS: usize = 2;
pub const WIDTH: usize = 5;
pub const WIRES: usize = SLOTS + GROUPS;
pub const DEPTH: usize = LGK + 1;
pub const DEGREE: usize = WIDTH + 2;
pub const NC: usize = DEGREE + 1;
pub const PAD: usize = TAIL + 32 * 256;
pub const MASK: usize = PAD + 3 * WIRES;
pub const END: usize = MASK + 3 * NC * DEPTH;
const _: () = assert!(
    GROUPS * WIDTH == SLOTS
        && END <= SIZE
        && (1 << DEPTH) == 2 * K
        && K > WIRES
        && PAD % 32 == 0
        && SECRET + artemis::T <= AUX
        && Z == INV + 3 * GROUPS * K
);

type Row = [E; WIRES];
type Coeff = [E; NC];

/// All these challenges are sampled AFTER the main hiding commitment.
pub struct Check {
    pub s: E,
    pub rho: [E; GROUPS],
    pub lambda: [E; 5],
}

impl Check {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            s: sample(ch),
            rho: std::array::from_fn(|_| sample(ch)),
            lambda: std::array::from_fn(|_| sample(ch)),
        }
    }

    // Sum of the two normalizations' right hand sides. No division by 1-s.
    pub fn bias(&self) -> E {
        let mut a = E::ONE;
        let mut s = self.s;
        for _ in 0..DEPTH - 1 {
            a *= E::ONE + s;
            s = s.square();
        }
        a * (self.rho[0] + self.rho[1])
    }

    // MLE of j -> s^j on the real half, zero on the terminal-pad half.
    pub fn weight(&self, path: &[E]) -> E {
        assert_eq!(path.len(), DEPTH);
        let mut v = E::ONE - path[0];
        let mut s = self.s;
        for &r in path[1..].iter().rev() {
            v *= E::ONE - r + r * s;
            s = s.square();
        }
        v
    }

    /// Returns the normalization term (degree 7), and the weighted
    /// reciprocal-sum term (degree 5). dP is the directional derivative.
    #[inline(always)]
    fn components(&self, v: &[E], weight: E) -> (E, E) {
        let mut norm = E::ZERO;
        let mut reads = E::ZERO;
        for g in 0..GROUPS {
            let start = g * WIDTH;
            let mut prod = v[start];
            let mut deriv = self.lambda[typ(start)];
            for i in start + 1..start + WIDTH {
                deriv = deriv * v[i] + self.lambda[typ(i)] * prod;
                prod *= v[i];
            }
            let inv = v[SLOTS + g];
            norm += inv * prod * self.rho[g];
            reads += inv * deriv;
        }
        (norm * weight, reads)
    }
    pub fn terminal(&self, v: &[E], path: &[E]) -> E {
        assert_eq!(v.len(), WIRES);
        let (a, b) = self.components(v, self.weight(path));
        a + b
    }
    pub fn initial(&self, w: &[F], lookup: &Lookup, table: &Table) -> E {
        let mut t = self.bias();
        for (k, &r) in self.lambda.iter().enumerate() {
            let pos = if k < 2 {
                HIST + k * TABLE
            } else {
                FREQ + OFF[k - 2]
            };
            let inv = lookup.table_inv(table, k);
            let z = inv
                .iter()
                .enumerate()
                .map(|(i, &x)| x * w[pos + i])
                .sum::<E>();
            t += r * z;
        }
        t
    }
    pub fn prove(
        &self,
        ch: &mut Ch,
        w: &[F],
        lookup: &Lookup,
        table: &Table,
    ) -> (Transcript, Trace) {
        let mut rows = vec![[E::ZERO; WIRES]; K];
        rows.par_iter_mut().enumerate().for_each(|(j, row)| {
            for (i, d) in row[..SLOTS].iter_mut().enumerate() {
                *d = lookup.denominator(w, i, j);
            }
            for g in 0..GROUPS {
                row[SLOTS + g] = ext(w, INV + g * 3 * K, j);
            }
        });
        let mut weights = powers(self.s, K);
        let pads: Row = std::array::from_fn(|i| read_e(&w[PAD + 3 * i..]));
        let masks: Vec<_> = (0..DEPTH).map(|i| mask(w, MASK + 3 * NC * i, NC)).collect();
        let mut pending = masks.iter().map(|p| sum(p)).sum::<E>();
        let total = self.initial(w, lookup, table) + pending * F::new(K as u64);
        send(ch, total);
        let mut target = total;
        let mut sofar = E::ZERO;
        let mut path = Vec::with_capacity(DEPTH);
        let mut rounds = Vec::with_capacity(DEPTH);
        for (round, g) in masks.iter().enumerate() {
            let n = K >> round;
            let mut values = if round == 0 {
                // Upper half is zero except for a different row for each pad.
                // Elsewhere homogeneity gives the entire line polynomial.
                let (a, b) = (WIRES..K)
                    .into_par_iter()
                    .map(|i| self.components(&rows[i], weights[i]))
                    .reduce(|| (E::ZERO, E::ZERO), |(a, b), (c, d)| (a + c, b + d));
                let mut v: Coeff = std::array::from_fn(|i| {
                    let x = E::ONE - E::from(F::new(i as u64));
                    let fifth = x.square().square() * x;
                    fifth * (b + x.square() * a)
                });
                for j in 0..WIRES {
                    let mut dummy = [E::ZERO; WIRES];
                    dummy[j] = pads[j];
                    v = add(v, self.line(&rows[j], &dummy, weights[j], E::ZERO));
                }
                v
            } else {
                (0..n)
                    .into_par_iter()
                    .map(|j| self.line(&rows[j], &rows[j + n], weights[j], weights[j + n]))
                    .reduce(|| [E::ZERO; NC], add)
            };
            pending -= sum(g);
            let factor = F::new(n as u64);
            let mut coef = interpolate(&mut values);
            coef[0] += (sofar + pending.halve()) * factor;
            for i in 0..NC {
                coef[i] += g[i] * factor;
            }
            assert_eq!(sum(&coef), target);
            let mut msg = vec![coef[0]];
            msg.extend_from_slice(&coef[2..]);
            let (r, y) = next(ch, &msg, target);
            target = y;
            path.push(r);
            rounds.push(msg);
            sofar += poly(g, r);
            if round == 0 {
                rows.par_iter_mut()
                    .zip(weights.par_iter_mut())
                    .for_each(|(v, t)| {
                        for x in v.iter_mut() {
                            *x *= E::ONE - r;
                        }
                        *t *= E::ONE - r;
                    });
                for i in 0..WIRES {
                    rows[i][i] += pads[i] * r;
                }
            } else {
                let (low, high) = rows.split_at_mut(n);
                let (u, v) = weights.split_at_mut(n);
                low.par_iter_mut()
                    .zip(high.par_iter())
                    .zip(u.par_iter_mut().zip(v.par_iter()))
                    .for_each(|((l, h), (a, &b))| {
                        for i in 0..WIRES {
                            l[i] += (h[i] - l[i]) * r;
                        }
                        *a += (b - *a) * r;
                    });
                rows.truncate(n);
                weights.truncate(n);
            }
        }
        let terminal = rows[0].to_vec();
        assert_eq!(weights[0], self.weight(&path));
        assert_eq!(target, self.terminal(&terminal, &path) + sofar);
        for &v in &terminal {
            send(ch, v);
        }
        (
            Transcript {
                total,
                rounds,
                terminal,
            },
            Trace { path, last: target },
        )
    }

    #[inline(always)]
    fn line(&self, a: &Row, b: &Row, wa: E, wb: E) -> Coeff {
        let step: Row = std::array::from_fn(|i| b[i] - a[i]);
        let mut cur = *a;
        let mut u = wa;
        std::array::from_fn(|_| {
            let (p, d) = self.components(&cur, u);
            for i in 0..WIRES {
                cur[i] += step[i];
            }
            u += wb - wa;
            p + d
        })
    }
}
fn add(mut a: Coeff, b: Coeff) -> Coeff {
    for i in 0..NC {
        a[i] += b[i];
    }
    a
}
/// Newton interpolation from the evaluations at 0,...,7.
fn interpolate(values: &mut Coeff) -> Coeff {
    let mut out = [E::ZERO; NC];
    let mut basis = [F::ZERO; NC];
    basis[0] = F::ONE;
    for d in 0..NC {
        for k in 0..=d {
            out[k] += values[0] * basis[k];
        }
        if d == DEGREE {
            break;
        }
        for k in 0..(NC - 1 - d) {
            values[k] = values[k + 1] - values[k];
        }
        let next = F::new((d + 1) as u64).inverse();
        let here = F::new(d as u64);
        for k in (1..=d + 1).rev() {
            basis[k] = (basis[k - 1] - here * basis[k]) * next;
        }
        basis[0] = -here * basis[0] * next;
    }
    out
}
pub fn replay(ch: &mut Ch, p: &Transcript) -> Trace {
    assert_eq!(p.rounds.len(), DEPTH);
    assert_eq!(p.terminal.len(), WIRES);
    send(ch, p.total);
    let mut last = p.total;
    let mut path = Vec::with_capacity(DEPTH);
    for msg in &p.rounds {
        assert_eq!(msg.len(), DEGREE);
        let (r, y) = next(ch, msg, last);
        path.push(r);
        last = y;
    }
    for &v in &p.terminal {
        send(ch, v);
    }
    Trace { path, last }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn e(i: usize) -> E {
        E::from_basis_coefficients_fn(|j| F::new((i * (j + 3) + 17 * j * j + 1) as u64))
    }
    fn check() -> Check {
        Check {
            s: e(161),
            rho: [e(12), e(13)],
            lambda: std::array::from_fn(|i| e(i + 101)),
        }
    }
    #[test]
    fn grouped_values_equal_ten_individual_reciprocals() {
        let c = check();
        for j in 1..100 {
            let mut row: Row = std::array::from_fn(|i| e(i + j));
            let mut sum = E::ZERO;
            for i in 0..SLOTS {
                sum += c.lambda[typ(i)] * row[i].inverse();
            }
            for g in 0..GROUPS {
                row[SLOTS + g] = (0..WIDTH)
                    .fold(E::ONE, |p, i| p * row[WIDTH * g + i])
                    .inverse();
            }
            let (a, b) = c.components(&row, e(j + 300));
            assert_eq!(a, (c.rho[0] + c.rho[1]) * e(j + 300));
            assert_eq!(b, sum);
            row[SLOTS] += E::ONE;
            assert_ne!(c.components(&row, e(j + 300)).0, a);
        }
    }
    #[test]
    fn independent_degree_seven_evaluation() {
        let c = check();
        let a: Row = std::array::from_fn(|i| e(i + 2));
        let b: Row = std::array::from_fn(|i| e(i + 32));
        let x = e(73);
        let mut grid = c.line(&a, &b, e(9), e(91));
        let coefficients = interpolate(&mut grid);
        let w: Row = std::array::from_fn(|j| a[j] + x * (b[j] - a[j]));
        let (p, d) = c.components(&w, e(9) + x * (e(91) - e(9)));
        assert_eq!(poly(&coefficients, x), p + d);
        for j in 0..WIRES {
            let mut dummy = [E::ZERO; WIRES];
            dummy[j] = e(j);
            assert_eq!(c.components(&dummy, e(1)), (E::ZERO, E::ZERO));
        }
    }
    #[test]
    fn lookup_denominator_zero_is_rejected() {
        let lk = Lookup {
            alpha: e(3),
            pole: [E::ZERO; 5],
        };
        let mut w = F::zero_vec(SIZE);
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| lk.fill(&mut w))).is_err()
        );
    }
}
