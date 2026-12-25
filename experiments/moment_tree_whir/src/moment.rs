//! Hidden virtual intervals over [box slots, point slots]. Unused slots are
//! empty ranges. The projected-gaps table and all field limbs are private.
use super::*;
pub const LOG: usize = LG + 7;
pub const SIZE: usize = 1 << LOG;
pub const QLOG: usize = LG + 5;
pub const QSIZE: usize = 1 << QLOG;
pub const TABLE: usize = 1024;
pub const GAP: u64 = 128 * 255 * 255; // all point and box virtual gaps
pub const POINT_GAP: u64 = 2_575_624;
pub const SHIFT: u64 = 1 << 23;
pub const EX: usize = 12 * K;
pub const V: usize = 13 * K;
pub const BOX: usize = 14 * K;
pub const LEN: usize = 15 * K;
pub const FREQ: usize = 16 * K;
pub const CSIZE: usize = 1024 + 2048 + 4096;
pub const HI: usize = 17 * K;
pub const LO: usize = HI + K;
pub const LT: usize = LO + K;
pub const EQ: usize = LT + 3 * K;
pub const LL: usize = EQ + 3 * K;
pub const STRIDE: usize = 11 * K;
pub const TILE: usize = HI + 2 * STRIDE;
pub const HIST: usize = TILE + 2 * K;
pub const PA: usize = 42 * K;
pub const PB: usize = 45 * K;
pub const INV: usize = 48 * K;
pub const SLOTS: usize = 16;
pub const Z: usize = INV + 3 * SLOTS * K;
pub const SECRET: usize = Z + artemis::CELLS;
pub const AUX: usize = 100 * K;
pub const C_MASK: usize = AUX + 6;
pub const Q_PAD: usize = AUX + 512;
pub const Q_MASK: usize = Q_PAD + 6;
pub const SALT: usize = AUX + 1024;
pub const TAIL: usize = SALT + 128 * 256;
pub const WIDTHS: [usize; 12] = [10, 11, 11, 10, 12, 12, 12, 12, 12, 12, 12, 12];
pub const OFF: [usize; 3] = [0, 1024, 3072];
pub const LENGTHS: [usize; 3] = [1024, 2048, 4096];
pub const fn typ(i: usize) -> usize {
    if i < 4 { i % 2 } else { 2 + WIDTHS[i - 4] - 10 }
}
const _: () = assert!(
    TAIL + 128 * 256 <= SIZE
        && SECRET + 6 <= AUX
        && C_MASK + 21 * 12 < Q_PAD
        && Q_MASK + QLOG * 9 < SALT
);
const _: () = assert!(
    1022u128 * (1023 * (POINT_GAP as u128) * (POINT_GAP as u128) + (1 << 48)) + (1 << 48)
        < 0xffff_ffff_0000_0001
);
pub fn check_bounds(ordered: &[u8]) {
    let (lo, hi) = ordered
        .par_chunks_exact(128)
        .map(|x| {
            let a = x.iter().map(|&y| (y as i64).pow(2)).sum::<i64>();
            let b = x.iter().map(|&y| y as i64).sum::<i64>();
            (a - 510 * b, a)
        })
        .reduce(
            || (i64::MAX, i64::MIN),
            |(x, y), (z, k)| (x.min(z), y.max(k)),
        );
    assert!((hi - lo) as u64 <= POINT_GAP);
}
pub fn base(j: usize) -> E {
    E::from_basis_coefficients_fn(|i| F::from_bool(i == j))
}
pub fn put(w: &mut [F], start: usize, i: usize, x: E) {
    for (k, &v) in digits(&x).iter().enumerate() {
        w[start + k * K + i] = v;
    }
}
pub fn eq(x: &[E]) -> Vec<E> {
    Poly::new_from_point(x, E::ONE).as_slice().to_vec()
}
pub fn at(x: &[E], i: usize) -> E {
    x.iter()
        .rev()
        .enumerate()
        .map(|(j, &r)| if i >> j & 1 == 1 { r } else { E::ONE - r })
        .product()
}
pub fn powers(r: E, n: usize) -> Vec<E> {
    let mut v = E::ONE;
    (0..n)
        .map(|_| {
            let y = v;
            v *= r;
            y
        })
        .collect()
}
pub fn witness(c: &search::Cover, secret: [F; artemis::T], rng: &mut StdRng) -> Vec<F> {
    let mut w = F::zero_vec(SIZE);
    assert!((1..=K).contains(&c.rows.len()));
    let mut pos = 0;
    let mut strict = 0;
    for (j, r) in c.rows.iter().enumerate() {
        let m = r.m;
        assert!((1..=index::LIMIT).contains(&m));
        let n = if r.z { 1 } else { m };
        let start = if r.z {
            assert!(m.is_power_of_two() && m > 1 && pos % m == 0 && !r.exc);
            pos + m / 2
        } else {
            POINT + pos
        };
        let g = &c.gaps[start..start + n];
        assert_eq!(g.iter().sum::<i64>(), r.u);
        assert_eq!(g.iter().map(|x| x.unsigned_abs().pow(2)).sum::<u64>(), r.v);
        assert!(!r.exc || m == 1);
        strict += m * r.exc as usize;
        let slack = (r.u as i128).pow(2) - (n - 1) as i128 * (r.v + r.delta) as i128;
        assert!(slack >= 0);
        let mut set = |start: usize, end: usize, mut v: u64| {
            for i in start..end {
                w[i * K + j] = F::new(v & ((1 << WIDTHS[i]) - 1));
                v >>= WIDTHS[i];
            }
            assert_eq!(v, 0);
        };
        set(0, 1, m as u64);
        set(
            1,
            4,
            (r.u + SHIFT as i64 * r.exc as i64).try_into().unwrap(),
        );
        set(4, 8, slack.try_into().unwrap());
        set(8, 12, r.delta);
        w[EX + j] = F::from_bool(r.exc);
        w[V + j] = F::new(r.v);
        w[BOX + j] = F::from_bool(r.z);
        w[LEN + j] = F::new(n as u64);
        pos += m;
    }
    assert_eq!(pos, N);
    assert_eq!(strict, c.stats.strict);
    for i in 0..12 {
        for j in 0..K {
            let k = OFF[WIDTHS[i] - 10] + w[i * K + j].as_canonical_u64() as usize;
            w[FREQ + k] += F::ONE;
        }
    }
    for x in &mut w[AUX..TAIL + 128 * 256] {
        *x = rng.random();
    }
    w[SECRET..SECRET + artemis::T].copy_from_slice(&secret);
    w
}
pub struct Table {
    pub hi: Vec<E>,
    pub lt: Vec<E>,
    pub ll: Vec<E>,
}
fn prefix(v: &[E]) -> Vec<E> {
    let mut s = E::ZERO;
    v.iter()
        .map(|&x| {
            let y = s;
            s += x;
            y
        })
        .collect()
}
pub fn box_len(lo: usize) -> usize {
    if lo == 0 { 2048 } else { 2 * index::lowbit(lo) }
}
impl Table {
    pub fn new(x: &[E]) -> Self {
        assert_eq!(x.len(), 21);
        let hi = eq(&x[1..11]);
        let lt = prefix(&hi);
        let ll = prefix(&eq(&x[11..]));
        Self { hi, lt, ll }
    }
    pub fn fill(&self, w: &mut [F]) {
        let mut pos = 0;
        for j in 0..K {
            let m = w[j].as_canonical_u64() as usize;
            let start = pos + if w[BOX + j] == F::ONE { m / 2 } else { 0 };
            let end = start + w[LEN + j].as_canonical_u64() as usize;
            for (side, idx) in [start, end].into_iter().enumerate() {
                let offset = side * STRIDE;
                let (a, b) = (idx / TABLE, idx % TABLE);
                w[HI + offset + j] = F::new(a as u64);
                w[LO + offset + j] = F::new(b as u64);
                put(w, LT + offset, j, self.lt[a]);
                put(w, EQ + offset, j, self.hi[a]);
                put(w, LL + offset, j, self.ll[b]);
                put(
                    w,
                    PA + 3 * K * side,
                    j,
                    self.lt[a] + self.hi[a] * self.ll[b],
                );
                w[TILE + side * K + j] = F::new(box_len(b) as u64);
                w[HIST + a] += F::ONE;
                w[HIST + TABLE + b] += F::ONE;
            }
            pos += m;
        }
        assert_eq!(pos, N);
    }
}
#[derive(Clone, Copy)]
pub struct Lookup {
    pub alpha: E,
    pub pole: [E; 5],
}
impl Lookup {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            alpha: sample(ch),
            pole: std::array::from_fn(|_| sample(ch)),
        }
    }
    pub fn table_inv(&self, t: &Table, i: usize) -> Vec<E> {
        let n = if i < 2 { TABLE } else { LENGTHS[i - 2] };
        let v: Vec<_> = (0..n)
            .map(|j| {
                let a = F::new(j as u64);
                let z = match i {
                    0 => t.lt[j] + self.alpha * t.hi[j],
                    1 => t.ll[j] + self.alpha * F::new(box_len(j) as u64),
                    _ => E::ZERO,
                };
                self.pole[i] - a - self.alpha * z
            })
            .collect();
        assert!(v.iter().all(|x| *x != E::ZERO));
        p3_field::batch_multiplicative_inverse(&v)
    }
    pub fn fill(&self, w: &mut [F]) {
        let inv: Vec<_> = (0..SLOTS)
            .into_par_iter()
            .map(|i| {
                let expr = gates::denom(self, i);
                let vals: Vec<_> = (0..K).map(|j| expr.eval(w, j)).collect();
                assert!(vals.iter().all(|x| *x != E::ZERO));
                p3_field::batch_multiplicative_inverse(&vals)
            })
            .collect();
        for (i, col) in inv.iter().enumerate() {
            for (j, &x) in col.iter().enumerate() {
                put(w, INV + 3 * K * i, j, x);
            }
        }
    }
}
