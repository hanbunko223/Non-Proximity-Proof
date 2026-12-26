//! Private flags for a complete balanced-tree cover. Coordinates and gaps
//! are virtual. The only digit lookups are two radix-4096 range checks.
use super::*;
pub const LOG: usize = 24;
pub const SIZE: usize = 1 << LOG;
pub const GLOG: usize = 21;
pub const GRID: usize = 1 << GLOG;
pub const QLOG: usize = GLOG + 2;
pub const QSIZE: usize = 1 << QLOG;
pub const GAP: u64 = 128 * 255 * 255;
pub const SHIFT: u64 = 1 << 23;
pub const RADIX: usize = 4096;
pub const A: usize = 0;
pub const EX: usize = SITES;
pub const LOW: usize = 2 * SITES;
pub const HIGH: usize = 3 * SITES;
pub const HIST: usize = 4 * SITES;
pub const AUX: usize = HIST + RADIX;
pub const G_PAD: usize = AUX;
pub const G_MASK: usize = G_PAD + 6;
pub const Q_PAD: usize = AUX + 256;
pub const Q_MASK: usize = Q_PAD + 6;
pub const DATA: usize = AUX + 512;
pub const RS_LANES: usize = 256;
pub const SALT: usize = DATA;
pub const INV: usize = SALT + RS_LANES * 256;
pub const Z: usize = INV + 6 * SITES;
pub const SECRET: usize = Z + artemis::CELLS;
const _: () = assert!(
    SITES + 2 < GRID
        && G_MASK + 9 * GLOG <= Q_PAD
        && Q_MASK + 9 * QLOG <= DATA
        && SECRET + artemis::T <= SIZE
        && DATA % 256 == 0
        && GAP < SHIFT
        && SHIFT + GAP < (1 << 24)
);
pub fn eq(x: &[E]) -> Vec<E> {
    Poly::new_from_point(x, E::ONE).as_slice().to_vec()
}
pub fn base(i: usize) -> E {
    E::from_basis_coefficients_fn(|k| F::from_bool(k == i))
}
pub fn at(x: &[E], i: usize) -> E {
    x.iter()
        .rev()
        .enumerate()
        .map(|(k, &r)| if i >> k & 1 == 1 { r } else { E::ONE - r })
        .product()
}
pub fn ext(w: &[F], offset: usize, i: usize) -> E {
    E::from_basis_coefficients_fn(|d| w[offset + d * SITES + i])
}
pub fn witness(c: &search::Cover, secret: [F; artemis::T], rng: &mut StdRng) -> Vec<F> {
    assert_eq!(c.active.len(), SITES);
    assert_eq!(c.gaps.len(), SITES);
    assert_eq!(c.active[0], 0);
    let mut w = F::zero_vec(SIZE);
    let mut strict = 0;
    for i in 0..SITES {
        let bit = c.active[i];
        assert!(bit <= 1);
        let gap = c.gaps[i];
        assert!(gap.unsigned_abs() <= GAP);
        let exception = bit != 0 && gap < 0;
        strict += exception as usize;
        assert!(!exception || i >= POINT);
        let v = (gap * bit as i64 + exception as i64 * SHIFT as i64) as usize;
        assert!(v < RADIX * RADIX);
        let (low, high) = (v % RADIX, v / RADIX);
        w[A + i] = F::new(bit as u64);
        w[EX + i] = F::from_bool(exception);
        w[LOW + i] = F::new(low as u64);
        w[HIGH + i] = F::new(high as u64);
        w[HIST + low] += F::ONE;
        w[HIST + high] += F::ONE;
    }
    assert_eq!(strict, c.stats.strict);
    for x in &mut w[AUX..INV] {
        *x = rng.random();
    }
    w[SECRET..SECRET + artemis::T].copy_from_slice(&secret);
    w
}
pub struct Lookup {
    pub pole: E,
    pub reciprocal: Vec<E>,
}
impl Lookup {
    pub fn draw(ch: &mut Ch) -> Self {
        let pole = sample(ch);
        let denoms: Vec<_> = (0..RADIX).map(|i| pole - F::new(i as u64)).collect();
        assert!(denoms.iter().all(|&x| x != E::ZERO));
        Self {
            pole,
            reciprocal: p3_field::batch_multiplicative_inverse(&denoms),
        }
    }
    pub fn fill(&self, w: &mut [F]) {
        let (inputs, rest) = w.split_at_mut(INV);
        rest[..6 * SITES]
            .par_chunks_mut(SITES)
            .enumerate()
            .for_each(|(k, v)| {
                let r: Vec<_> = self.reciprocal.iter().map(|x| digits(x)[k % 3]).collect();
                let col = LOW + (k / 3) * SITES;
                for (x, &n) in v.iter_mut().zip(&inputs[col..]) {
                    *x = r[n.as_canonical_u64() as usize]
                }
            });
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_range_and_multiplicities() {
        // Exhaust the signed integers around zero and the two SIFT extreme gaps.
        for gap in [-(GAP as i64), -49461, -1, 0, 1, 49460, 49461, GAP as i64] {
            let g = if gap < 0 {
                -F::new(gap.unsigned_abs())
            } else {
                F::new(gap as u64)
            };
            assert_eq!(g.as_canonical_u64() < (RADIX * RADIX) as u64, gap >= 0);
            let d = g + F::new(SHIFT) * F::from_bool(gap < 0);
            assert!(d.as_canonical_u64() < (RADIX * RADIX) as u64);
        }
        assert!(GAP < SHIFT && SHIFT + GAP < F::ORDER_U64);
    }
}
