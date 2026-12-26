//! A singleton [i,i+1) is implicit for each real row. Two private 12-bit
//! limbs encode 2^23 + distance^2 - cutoff. The lower half of the high
//! limb's histogram counts exactly the strictly closer rows.
use super::*;
include!("../../../moment_whir/lookup/src/bounds.rs");

pub const LOG: usize = 23;
pub const SIZE: usize = 1 << LOG;
pub const QLOG: usize = 21;
pub const QSIZE: usize = 1 << QLOG;
pub const RADIX: usize = 4096;
pub const SHIFT: u64 = 1 << 23;
pub const RS_LANES: usize = 128;

pub const HIST: usize = 2 * N;
pub const AUX: usize = HIST + 2 * RADIX;
pub const Q_PAD: usize = AUX;
pub const Q_MASK: usize = AUX + 6;
pub const DATA: usize = AUX + 256;
pub const SALT: usize = DATA;
pub const INV: usize = SALT + RS_LANES * 256;
pub const Z: usize = INV + 6 * N;
pub const SECRET: usize = Z + artemis::CELLS;
const _: () = assert!(
    GAP < SHIFT
        && SHIFT * 2 == (RADIX * RADIX) as u64
        && N + 2 <= W
        && QSIZE == 2 * W
        && Q_MASK + 9 * QLOG <= DATA
        && SECRET + artemis::T <= SIZE
);

pub fn eq(x: &[E]) -> Vec<E> {
    Poly::new_from_point(x, E::ONE).as_slice().to_vec()
}
pub fn at(x: &[E], i: usize) -> E {
    x.iter()
        .rev()
        .enumerate()
        .map(|(b, &r)| if i >> b & 1 == 1 { r } else { E::ONE - r })
        .product()
}
pub fn base(i: usize) -> E {
    E::from_basis_coefficients_fn(|k| F::from_bool(i == k))
}

fn split(gap: i64) -> [usize; 2] {
    assert!(gap.unsigned_abs() < SHIFT);
    let shifted = (gap + SHIFT as i64) as usize;
    [shifted % RADIX, shifted / RADIX]
}

pub fn witness(gaps: &[i64], h: usize, secret: [F; artemis::T], rng: &mut StdRng) -> Vec<F> {
    assert_eq!(gaps.len(), N);
    let mut w = F::zero_vec(SIZE);
    for (i, &gap) in gaps.iter().enumerate() {
        assert!(gap.unsigned_abs() <= GAP);
        for (j, v) in split(gap).into_iter().enumerate() {
            w[j * N + i] = F::new(v as u64);
            w[HIST + j * RADIX + v] += F::ONE;
        }
    }
    assert_eq!(
        w[HIST + RADIX..HIST + RADIX + RADIX / 2]
            .iter()
            .copied()
            .sum::<F>(),
        F::new(h as u64)
    );
    for x in &mut w[AUX..INV] {
        *x = rng.random();
    }
    w[SECRET..SECRET + artemis::T].copy_from_slice(&secret);
    w
}

// Draw only after the first salted RS commitment fixes both digit columns
// and both complete histograms. Separate poles prevent limb substitution.
pub struct Lookup {
    pub point: Vec<E>,
    pub poles: [E; 2],
    pub tables: [Vec<E>; 2],
}
impl Lookup {
    pub fn draw(ch: &mut Ch) -> Self {
        let point = (0..20).map(|_| sample(ch)).collect();
        let poles = std::array::from_fn(|_| sample(ch));
        let tables = poles.map(|pole| {
            let d: Vec<_> = (0..RADIX).map(|i| pole - F::new(i as u64)).collect();
            assert!(d.iter().all(|&v| v != E::ZERO));
            p3_field::batch_multiplicative_inverse(&d)
        });
        Self {
            point,
            poles,
            tables,
        }
    }
    pub fn fill(&self, w: &mut [F]) {
        let (inputs, rest) = w.split_at_mut(INV);
        rest[..6 * N]
            .par_chunks_mut(N)
            .enumerate()
            .for_each(|(k, dst)| {
                let map: Vec<_> = self.tables[k / 3]
                    .iter()
                    .map(|v| digits(v)[k % 3])
                    .collect();
                for (y, x) in dst.iter_mut().zip(&inputs[(k / 3) * N..]) {
                    *y = map[x.as_canonical_u64() as usize];
                }
            });
    }
}

// The two real halves contain N products each. Padding cannot contribute
// to either histogram or to the signed gap equation.
pub struct Checks {
    pub beta: Vec<E>,
    pub weights: [E; 2],
}
impl Checks {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            beta: (0..20).map(|_| sample(ch)).collect(),
            weights: std::array::from_fn(|_| sample(ch)),
        }
    }
    pub fn prove(
        &self,
        ch: &mut Ch,
        w: &[F],
        lk: &Lookup,
    ) -> (quadratic::Transcript, quadratic::Trace) {
        let mut a = E::zero_vec(QSIZE);
        let mut b = E::zero_vec(QSIZE);
        let t = eq(&self.beta);
        let total = (self.weights[0] + self.weights[1]) * t[..N].par_iter().copied().sum::<E>();
        a.par_chunks_mut(8192)
            .zip(b.par_chunks_mut(8192))
            .enumerate()
            .for_each(|(idx, (aa, bb))| {
                let j = idx * 8192 / W;
                let start = idx * 8192 % W;
                for k in 0..aa.len().min(N.saturating_sub(start)) {
                    let i = start + k;
                    aa[k] = E::from_basis_coefficients_fn(|d| w[INV + (3 * j + d) * N + i]);
                    bb[k] = self.weights[j] * t[i] * (lk.poles[j] - w[j * N + i]);
                }
            });
        a[QSIZE - 2] = read_e(&w[Q_PAD..]);
        b[QSIZE - 1] = read_e(&w[Q_PAD + 3..]);
        quadratic::run(ch, w, a, b, total, Q_MASK)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_digits_at_threshold_and_extremes() {
        for g in [
            -(128 * 255 * 255),
            -(GAP as i64),
            -4097,
            -4096,
            -1,
            0,
            1,
            4095,
            4096,
            GAP as i64,
            128 * 255 * 255,
        ] {
            let [lo, hi] = split(g);
            assert!(lo < RADIX && hi < RADIX);
            assert_eq!((hi * RADIX + lo) as i64 - SHIFT as i64, g);
            assert_eq!(hi < RADIX / 2, g < 0);
        }
    }
}
