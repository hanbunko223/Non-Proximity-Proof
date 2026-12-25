//! Batch all remaining equations into the same hiding WHIR opening.
//! Dense weights for the prover. The verifier evaluates the identical
//! form from public factors and the fixed median topology.
use super::*;
use gates::{Geometry, Quad, Trace, Transcript};
use layout::*;
type Rel = CommittedRelation<E>;
pub struct Claims<'a> {
    pub h: usize,
    pub geometry: &'a Geometry,
    pub quad: &'a Quad,
    pub lookup: &'a Lookup,
    pub gates: &'a [Transcript; 2],
    pub paths: &'a [Trace; 2],
    pub early: &'a seed::Probe,
}
fn mask(out: &mut [E], path: &[E], off: usize, initial: E, last: E) {
    let z = initial * F::new(1 << (path.len() - 1));
    for (j, &r) in path.iter().enumerate() {
        let mut t = last;
        for k in 0..3 {
            put(
                out,
                off + 9 * j + 3 * k,
                if k == 0 { z.double() } else { z } + t,
            );
            t *= r;
        }
    }
}
fn put(out: &mut [E], i: usize, t: E) {
    for k in 0..3 {
        out[i - AUX + k] += t * base(k)
    }
}
fn progression(r: E, n: usize) -> Vec<E> {
    let mut a = E::zero_vec(n);
    a.par_chunks_mut(4096).enumerate().for_each(|(j, v)| {
        let mut b = r.exp_u64((j * 4096) as u64);
        for z in v {
            *z = b;
            b *= r
        }
    });
    a
}
// Use one formal boundary variable s. A selected [l,r) contributes
// s^l-s^r, so every real row has multiplicity one iff the sum is 1-s^N.
fn cover_dense(v: &mut [E], s: E, c: E) {
    let mut powers = progression(s, N + 1);
    let bounds = index::cuts();
    let mut box_weights = E::zero_vec(POINT);
    for (b, pair) in box_weights[index::LEAVES..]
        .iter_mut()
        .zip(bounds.windows(2))
    {
        *b = powers[pair[0]] - powers[pair[1]]
    }
    for i in (1..index::LEAVES).rev() {
        box_weights[i] = box_weights[2 * i] + box_weights[2 * i + 1]
    }
    for i in 0..N {
        powers[i] = powers[i] - powers[i + 1]
    }
    add(v, 0, &box_weights, c);
    add(v, POINT, &powers[..N], c);
}
// Evaluate all heap-indexed box coefficients without enumerating boxes.
// At depth d there are at most two different subtree lengths. A right
// child shifts every descendant exponent by floor(len/2).
fn boxes_at(x: &[E], s: E) -> E {
    let mut total = E::ZERO;
    for d in 0..=18 {
        let mut a = N >> d;
        let mut vals = [
            E::ONE - s.exp_u64(a as u64),
            E::ONE - s.exp_u64((a + 1) as u64),
        ];
        for level in (1..=d).rev() {
            let first = N >> (level - 1);
            let t = x[x.len() - d + level - 1];
            vals = std::array::from_fn(|j| {
                let size = first + j;
                let l = size / 2;
                let r = size - l;
                // Some rounded-up sizes cannot arise at this level.
                // Only compute states that have a parent in the real tree.
                if r > a + 1 {
                    return E::ZERO;
                }
                (E::ONE - t) * vals[l - a] + t * s.exp_u64(l as u64) * vals[r - a]
            });
            a = first;
        }
        total += at(&x[..x.len() - d], 1) * vals[0];
    }
    total
}
// Sum chi_x(offset+i) * ratio^i * product chi_factor(i) for i<n.
// Low-to-high digit DP carries the offset and borrows for i-n.
fn segment(x: &[E], offset: usize, n: usize, factors: &[&[E]], mut ratio: E) -> E {
    let mut dp = [[E::ONE, E::ZERO], [E::ZERO, E::ZERO]];
    for (k, &z) in x.iter().rev().enumerate() {
        let mut next = [[E::ZERO; 2]; 2];
        let mut weights = [E::ONE, ratio];
        for &v in factors {
            let b = if k < v.len() {
                v[v.len() - 1 - k]
            } else {
                E::ZERO
            };
            weights[0] *= E::ONE - b;
            weights[1] *= b;
        }
        for c in 0..2 {
            for borrow in 0..2 {
                for b in 0..2 {
                    let a = b + c + ((offset >> k) & 1);
                    let br = usize::from(b < borrow + ((n >> k) & 1));
                    next[a >> 1][br] +=
                        dp[c][borrow] * weights[b] * if a & 1 == 1 { z } else { E::ONE - z };
                }
            }
        }
        dp = next;
        ratio = ratio.square();
    }
    dp[0][1]
}
fn add(a: &mut [E], off: usize, v: &[E], scale: E) {
    a[off..off + v.len()]
        .par_iter_mut()
        .zip(v)
        .for_each(|(z, &b)| *z += scale * b)
}
fn dot_segment(x: &[E], off: usize, v: &[E]) -> E {
    // The last six variables are Boolean in the terminal WHIR cube.
    let k = x
        .iter()
        .rev()
        .take_while(|&&r| r == E::ZERO || r == E::ONE)
        .count()
        .min(6);
    let step = 1 << k;
    let lane = x[x.len() - k..]
        .iter()
        .fold(0usize, |a, &b| 2 * a + usize::from(b == E::ONE));
    let start = (lane + step - off % step) % step;
    let a = eq(&x[..12]);
    let b = eq(&x[12..x.len() - k]);
    (start..v.len())
        .step_by(step)
        .map(|i| {
            let j = off + i;
            v[i] * a[j >> 12] * b[(j & 4095) >> k]
        })
        .sum()
}
pub struct Linear {
    target: E,
    probe: seed::Probe,
    rs: E,
    // factors = geometry weight, geometry terminal, quad terminal, quad weight.
    factors: [Vec<E>; 4],
    // For each column, weights for 1, mu, mu*chi_g, chi_q, beta*chi_q.
    coeff: [[E; 5]; 10],
    small: Vec<(usize, Vec<E>)>,
    cover: E,
    s: E,
    no_box: E,
    no_dummy: E,
}
impl Linear {
    pub fn new(ch: &mut Ch, c: Claims, auth: (Vec<E>, E)) -> Self {
        let [
            ga,
            gb,
            gt,
            gm,
            qa,
            qb,
            qt,
            qm,
            rs,
            ipa,
            cover,
            s,
            no_box,
            no_dummy,
            exceptions,
            ranges,
        ] = std::array::from_fn(|_| sample(ch));
        let [p, q] = c.gates;
        let [gp, qp] = c.paths;
        let x = &gp.path;
        let y = &qp.path;
        let beta = &c.quad.point;
        let low = &y[2..];
        let hi = eq(&y[..2]);
        let w = c.quad.weights;
        let btot = segment(beta, 0, SITES, &[], E::ONE);
        let qbias = (w[2] + w[3]) * btot;
        let bbias = segment(low, 0, SITES, &[beta], E::ONE)
            * ((hi[2] * w[2] + hi[3] * w[3]) * c.lookup.pole - hi[0] * w[0] - hi[1] * w[1]);
        let target = ga * p.terminal[0]
            + gb * p.terminal[1]
            + gt * p.total
            + gm * (gp.last - p.terminal[0] * p.terminal[1])
            + qa * q.terminal[0]
            + qb * (q.terminal[1] - bbias)
            + qt * (q.total - qbias)
            + qm * (qp.last - q.terminal[0] * q.terminal[1])
            + rs * c.early.rhs
            + ipa * auth.1
            + cover * (E::ONE - s.exp_u64(N as u64))
            + exceptions * F::new(c.h as u64);
        let mut aux = E::zero_vec(512);
        put(&mut aux, G_PAD, ga * at(x, GRID - 2));
        put(&mut aux, G_PAD + 3, gb * at(x, GRID - 1));
        put(&mut aux, Q_PAD, qa * at(y, QSIZE - 2));
        put(&mut aux, Q_PAD + 3, qb * at(y, QSIZE - 1));
        mask(&mut aux, x, G_MASK, gt, gm);
        mask(&mut aux, y, Q_MASK, qt, qm);
        let mut z = auth.0;
        let ls = eq(&x[9..]);
        z.par_iter_mut().for_each(|t| *t *= ipa);
        z[..artemis::CELLS]
            .par_chunks_mut(4096)
            .enumerate()
            .for_each(|(k, col)| {
                let f = gb * base(k / 8) * F::new(1 << (8 * (k % 8)));
                for (t, &a) in col.iter_mut().zip(&ls) {
                    *t += f * a
                }
            });
        let hist = c.lookup.reciprocal.iter().map(|&a| -ranges * a).collect();
        let small = vec![(AUX, aux), (Z, z), (HIST, hist)];
        let mut coeff = [[E::ZERO; 5]; 10];
        coeff[0][2] = ga;
        coeff[1][0] = exceptions;
        coeff[1][1] = -gt * F::new(SHIFT);
        coeff[2][1] = gt;
        coeff[3][1] = gt * F::new(RADIX as u64);
        for j in 0..4 {
            coeff[j][4] = qb * hi[j] * w[j] * if j < 2 { E::ONE } else { -E::ONE };
            if j < 2 {
                coeff[j][3] = qa * hi[j]
            } else {
                for k in 0..3 {
                    let pos = 4 + (j - 2) * 3 + k;
                    coeff[pos][3] = qa * hi[j] * base(k);
                    coeff[pos][0] = ranges * base(k);
                }
            }
        }
        Self {
            target,
            probe: c.early.clone(),
            rs,
            factors: [
                c.geometry.point.clone(),
                x.clone(),
                low.to_vec(),
                beta.clone(),
            ],
            small,
            coeff,
            cover,
            s,
            no_box,
            no_dummy,
        }
    }
    fn offset(i: usize) -> usize {
        if i < 4 {
            i * SITES
        } else {
            INV + (i - 4) * SITES
        }
    }
    pub fn dense(&self) -> Vec<E> {
        let mut v = E::zero_vec(SIZE);
        let (early, tail) = self.probe.dense();
        add(&mut v, 0, &early, self.rs);
        add(&mut v, SALT, &tail, self.rs);
        drop(early);
        drop(tail);
        let [mu, g, q, beta] = self.factors.each_ref().map(|x| eq(x));
        for (j, col) in self.coeff.iter().enumerate() {
            let off = Self::offset(j);
            v[off..off + SITES]
                .par_iter_mut()
                .enumerate()
                .for_each(|(i, z)| {
                    if j < 4 {
                        *z += col[0]
                            + mu[i] * (col[1] + col[2] * g[i])
                            + q[i] * (col[3] + col[4] * beta[i]);
                    } else {
                        *z = col[0] + q[i] * col[3];
                    }
                })
        }
        for (off, vals) in &self.small {
            add(&mut v, *off, vals, E::ONE)
        }
        cover_dense(&mut v, self.s, self.cover);
        v[0] += self.no_dummy;
        for z in &mut v[EX..EX + POINT] {
            *z += self.no_box;
        }
        v
    }
    pub fn at(&self, x: &[E]) -> E {
        let [mu, g, q, beta] = self.factors.each_ref().map(|x| x.as_slice());
        let mut total = self.probe.at(x) * self.rs;
        for (i, col) in self.coeff.iter().enumerate() {
            let off = Self::offset(i);
            let groups: [&[&[E]]; 5] = [&[], &[mu], &[mu, g], &[q], &[q, beta]];
            for (&weight, axes) in col.iter().zip(groups) {
                if weight != E::ZERO {
                    total += weight * segment(x, off, SITES, axes, E::ONE)
                }
            }
        }
        total += self.cover
            * (boxes_at(x, self.s) + (E::ONE - self.s) * segment(x, POINT, N, &[], self.s));
        total += self.no_dummy * at(x, 0) + self.no_box * segment(x, EX, POINT, &[], E::ONE);
        for (off, vals) in &self.small {
            total += dot_segment(x, *off, vals)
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
                eval: Evaluator(std::sync::Arc::new(move |x| self.at(x))),
            },
            coeff: E::ONE,
        });
        a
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

#[cfg(test)]
mod tests {
    use super::*;
    fn point(n: usize) -> Vec<E> {
        (0..n)
            .map(|i| {
                E::from_basis_coefficients_fn(|j| F::new((11 + i * i + 37 * j + 19 * i * j) as u64))
            })
            .collect()
    }
    #[test]
    fn shifted_digit_dp_matches_direct_sum() {
        let x = point(12);
        let z = point(10);
        let v = point(9);
        let r = E::from(F::new(389));
        for off in [0, 1, 3, 127, 512, 2049] {
            for n in [1, 4, 255, 327, 511] {
                let expected = (0..n)
                    .map(|i| at(&x, i + off) * at(&z, i) * at(&v, i) * r.exp_u64(i as u64))
                    .sum::<E>();
                assert_eq!(segment(&x, off, n, &[&z, &v], r), expected);
            }
        }
    }
    #[test]
    fn coverage_and_implicit_verifier() {
        let s = point(4)[1];
        let goal = E::ONE - s.exp_u64(N as u64);
        let mut coeff = E::zero_vec(SITES);
        cover_dense(&mut coeff, s, E::ONE);
        assert_eq!(coeff[1], goal);
        let x = point(LOG);
        let mut dot = E::ZERO;
        let a = eq(&x[..12]);
        let b = eq(&x[12..]);
        for (i, &v) in coeff.iter().enumerate() {
            dot += a[i >> 12] * b[i & 4095] * v;
        }
        assert_eq!(
            dot,
            boxes_at(&x, s) + (E::ONE - s) * segment(&x, POINT, N, &[], s)
        );
        let split = coeff[2] + coeff[3];
        assert_eq!(split, goal);
        assert_ne!(coeff[2], goal, "missing right subtree");
        assert_ne!(coeff[2] + coeff[2], goal, "duplicate equal-sized subtree");
        assert_ne!(split + coeff[4], goal, "overlap");
        let mut singleton = coeff[POINT..].iter().copied().sum::<E>();
        assert_eq!(singleton, goal);
        singleton -= coeff[SITES - 1];
        assert_ne!(singleton, goal, "gap at database endpoint");
        let b = index::cuts();
        for i in [0, 50, 123456, index::LEAVES - 1] {
            let j = index::LEAVES + i;
            let points = coeff[POINT + b[i]..POINT + b[i + 1]]
                .iter()
                .copied()
                .sum::<E>();
            assert_eq!(coeff[j], points);
        }
    }
}
