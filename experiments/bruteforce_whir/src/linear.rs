//! One opening covers every digit, both histograms, the masked product
//! sumcheck, the first RS commitment and the database projection.
use super::*;
use layout::*;
use quadratic::{Trace, Transcript};
#[path = "../../whir_common/weights.rs"]
mod weights;
use weights::*;

type Rel = CommittedRelation<E>;
pub struct Claims<'a> {
    pub h: usize,
    pub lookup: &'a Lookup,
    pub checks: &'a Checks,
    pub gate: &'a Transcript,
    pub trace: &'a Trace,
    pub early: seed::Probe,
}

pub struct Linear {
    target: E,
    probe: seed::Probe,
    rs: E,
    // The two digits get chi_x and chi_y * chi_beta. Each inverse
    // component gets 1 and chi_y. Here y omits the limb selector bit.
    factors: [Vec<E>; 3],
    digits: [[E; 2]; 2],
    reciprocals: [[E; 2]; 6],
    small: Vec<(usize, Vec<E>)>,
}

impl Linear {
    pub fn new(ch: &mut Ch, c: Claims, auth: (Vec<E>, E)) -> Self {
        // These independent combination weights come after all messages.
        let [qa, qb, qt, qm, rs, ipa, gap, strict, lo, hi] = std::array::from_fn(|_| sample(ch));
        let ranges = [lo, hi];
        let x = &c.lookup.point;
        let beta = &c.checks.beta;
        let y = &c.trace.path;
        let field = [E::ONE - y[0], y[0]];
        let within = &y[1..];
        let wt = c.checks.weights;
        let mass = segment(beta, 0, N, &[], E::ONE);
        let b_bias = segment(within, 0, N, &[beta], E::ONE)
            * (field[0] * wt[0] * c.lookup.poles[0] + field[1] * wt[1] * c.lookup.poles[1]);
        let t = &c.gate.terminal;
        let target = qa * t[0]
            + qb * (t[1] - b_bias)
            + qt * (c.gate.total - (wt[0] + wt[1]) * mass)
            + qm * (c.trace.last - t[0] * t[1])
            + rs * c.early.rhs
            + ipa * auth.1
            + gap * F::new(SHIFT) * segment(x, 0, N, &[], E::ONE)
            + strict * F::new(c.h as u64);

        let mut aux = E::zero_vec(DATA - AUX);
        put(&mut aux, Q_PAD, qa * at(y, QSIZE - 2));
        put(&mut aux, Q_PAD + 3, qb * at(y, QSIZE - 1));
        mask(&mut aux, y, Q_MASK, qt, qm);

        // Reconstruct the authentic gap MLE at x from the same projected
        // cells as the six masked group equalities. No gap value is opened.
        let mut z = auth.0;
        assert_eq!(z.len(), artemis::CELLS + artemis::T);
        z.par_iter_mut().for_each(|t| *t *= ipa);
        let low = eq(&x[8..]);
        z[..artemis::CELLS]
            .par_chunks_mut(4096)
            .enumerate()
            .for_each(|(k, col)| {
                let scale = gap * base(k / 8) * F::new(1 << (8 * (k % 8)));
                for (a, &b) in col.iter_mut().zip(&low) {
                    *a -= scale * b;
                }
            });

        let mut hist = E::zero_vec(2 * RADIX);
        for j in 0..2 {
            for i in 0..RADIX {
                hist[j * RADIX + i] = -ranges[j] * c.lookup.tables[j][i];
            }
        }
        // hi < 2048 iff distance^2 < cutoff. Equality is allowed.
        for v in &mut hist[RADIX..RADIX + RADIX / 2] {
            *v += strict;
        }
        let digits = std::array::from_fn(|j| {
            [
                gap * F::new(if j == 0 { 1 } else { RADIX as u64 }),
                -qb * field[j] * wt[j],
            ]
        });
        let reciprocals =
            std::array::from_fn(|k| [ranges[k / 3] * base(k % 3), qa * field[k / 3] * base(k % 3)]);
        Self {
            target,
            probe: c.early,
            rs,
            factors: [x.clone(), within.to_vec(), beta.clone()],
            digits,
            reciprocals,
            small: vec![(HIST, hist), (AUX, aux), (Z, z)],
        }
    }

    pub fn dense(&self) -> Vec<E> {
        let mut v = E::zero_vec(SIZE);
        let (early, tail) = self.probe.dense();
        add(&mut v, 0, &early, self.rs);
        add(&mut v, SALT, &tail, self.rs);
        drop((early, tail));
        let [x, y, beta] = self.factors.each_ref().map(|v| eq(v));
        v[..2 * N]
            .par_chunks_mut(N)
            .enumerate()
            .for_each(|(j, col)| {
                let [a, b] = self.digits[j];
                col.par_iter_mut()
                    .enumerate()
                    .for_each(|(i, z)| *z += a * x[i] + b * y[i] * beta[i]);
            });
        v[INV..Z]
            .par_chunks_mut(N)
            .enumerate()
            .for_each(|(j, col)| {
                let [a, b] = self.reciprocals[j];
                for (z, &q) in col.iter_mut().zip(&y) {
                    *z = a + b * q;
                }
            });
        for (i, vals) in &self.small {
            add(&mut v, *i, vals, E::ONE);
        }
        v
    }

    // The verifier never enumerates all N slots or builds the dense vector.
    fn at(&self, p: &[E]) -> E {
        assert_eq!(p.len(), LOG);
        let [x, y, beta] = self.factors.each_ref().map(|v| v.as_slice());
        let mut total = self.rs * self.probe.at(p);
        for (j, &[a, b]) in self.digits.iter().enumerate() {
            total += a * segment(p, j * N, N, &[x], E::ONE)
                + b * segment(p, j * N, N, &[y, beta], E::ONE);
        }
        for (j, &[a, b]) in self.reciprocals.iter().enumerate() {
            let start = INV + j * N;
            total += a * segment(p, start, N, &[], E::ONE) + b * segment(p, start, N, &[y], E::ONE);
        }
        for (i, vals) in &self.small {
            total += dot_segment(p, *i, vals);
        }
        total
    }
    pub fn verifier(self, dense: bool) -> Rel {
        if dense {
            return relation(self.dense(), self.target);
        }
        let mut a = Rel::empty();
        a.target = self.target;
        a.source.constraints.push(SourceConstraint {
            term: SourceTerm::Deferred {
                arity: LOG,
                bound: vec![],
                eval: Evaluator(std::sync::Arc::new(move |p| self.at(p))),
            },
            coeff: E::ONE,
        });
        a
    }
    pub fn prover(self, w: &[F]) -> Rel {
        let a = self.dense();
        assert_eq!(a.len(), w.len());
        assert_eq!(
            a.par_iter().zip(w).map(|(&x, &y)| x * y).sum::<E>(),
            self.target
        );
        relation(a, self.target)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Exercise the digit and count equations in isolation, with the true
    // gap projection held fixed. Protocol tests separately check the IPA.
    fn satisfies(h: usize, change: fn(&mut [F])) -> bool {
        let mut rng = StdRng::from_seed([41; 32]);
        let mut gaps = vec![0i64; N];
        gaps[0] = -1;
        gaps[N - 1] = 1;
        let mut w = witness(&gaps, 1, [F::ZERO; artemis::T], &mut rng);
        change(&mut w);
        let first = seed::commit(&w, &mut rng);
        let mut ch = Ch::from_hasher(first.root.to_vec(), Sha);
        let lookup = Lookup::draw(&mut ch);
        lookup.fill(&mut w);
        artemis::Projection::new(&lookup.point).write(&gaps, &mut w[Z..Z + artemis::CELLS]);
        let (_, early) = first.open(&mut ch);
        let checks = Checks::draw(&mut ch);
        let (gate, trace) = checks.prove(&mut ch, &w, &lookup);
        let c = Claims {
            h,
            lookup: &lookup,
            checks: &checks,
            gate: &gate,
            trace: &trace,
            early,
        };
        let auth = (E::zero_vec(artemis::CELLS + artemis::T), E::ZERO);
        let relation = Linear::new(&mut ch, c, auth);
        let lhs = relation
            .dense()
            .par_iter()
            .zip(&w)
            .map(|(&x, &y)| x * y)
            .sum::<E>();
        lhs == relation.target
    }

    #[test]
    fn singleton_position_and_strict_count_are_enforced() {
        assert!(satisfies(1, |_| {}));
        assert!(!satisfies(0, |_| {}));
        // Preserve both histograms and the strict count, but exchange two rows.
        assert!(!satisfies(1, |w| {
            w.swap(0, N - 1);
            w.swap(N, 2 * N - 1);
        }));
        // Falsify the count by moving one frequency across the cutoff while
        // keeping the histogram mass, the digits and their projection intact.
        assert!(!satisfies(0, |w| {
            let mid = HIST + RADIX + RADIX / 2;
            w[mid - 1] -= F::ONE;
            w[mid] += F::ONE;
        }));
    }
}
