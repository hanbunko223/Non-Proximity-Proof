//! A virtual gap vector and interval weight vector are used only to run
//! the first sumcheck. The hiding PCS commits none of their individual rows.
use super::*;
pub const LOG: usize = LGK + if cfg!(feature = "compact") { 5 } else { 6 };
pub const SIZE: usize = 1 << LOG;
pub const QLOG: usize = LGK + if cfg!(feature = "compact") { 3 } else { 4 };
pub const QSIZE: usize = 1 << QLOG;
pub const EX: usize = 8 * K;
pub const V: usize = 9 * K;
pub const FREQ: usize = 10 * K;
pub const CSIZE: usize = 1024 + 2048 + 4096;
pub const HI: usize = 11 * K;
pub const SLOTS: usize = 10;
pub const WIDTHS: [usize; 8] = [10, 11, 11, 10, 12, 12, 12, 12];
pub const LENGTHS: [usize; 3] = [1024, 2048, 4096];
pub const OFF: [usize; 3] = [0, 1024, 3072];
pub const fn typ(i: usize) -> usize {
    if i < 2 { i } else { 2 + WIDTHS[i - 2] - 10 }
}
pub const LO: usize = HI + K;
pub const LT: usize = LO + K;
pub const EQ: usize = LT + 3 * K;
pub const LL: usize = EQ + 3 * K;
pub const HIST: usize = LL + 3 * K;
pub const INV: usize = HIST + K;
#[cfg(feature = "compact")]
const INVERSES: usize = packed::GROUPS;
#[cfg(not(feature = "compact"))]
const INVERSES: usize = SLOTS;
pub const Z: usize = INV + INVERSES * 3 * K;
pub const SECRET: usize = Z + artemis::CELLS;
pub const AUX: usize = SECRET + K;
pub const C_MASK: usize = AUX + 6;
pub const Q_PAD: usize = AUX + 512;
pub const Q_MASK: usize = Q_PAD + 6;
pub const SALT: usize = AUX + 1024;
pub const TAIL: usize = SALT + 32 * 256;
pub const SHIFT: u64 = 1 << 23;
pub const TABLE: usize = 1024;
const _: () =
    assert!(TAIL + 32 * 256 <= SIZE && C_MASK + 20 * 12 <= Q_PAD && Q_MASK + QLOG * 9 <= SALT);
include!("bounds.rs");
const _: () =
    assert!(1023u128 * 1022 * (GAP as u128) * (GAP as u128) + (1 << 48) < 0xffff_ffff_0000_0001);
pub fn base(j: usize) -> E {
    E::from_basis_coefficients_fn(|k| F::from_bool(j == k))
}
pub fn row(w: &[F], j: usize) -> [F; 5] {
    let e = w[EX + j];
    let u = w[K + j] + w[2 * K + j] * F::new(1 << 11) + w[3 * K + j] * F::new(1 << 22);
    let d = (4..8)
        .rev()
        .fold(F::ZERO, |a, b| a * F::new(4096) + w[b * K + j]);
    [w[j], u - e * F::new(SHIFT), w[V + j], d, e]
}
pub fn witness(rows: &[u8], secret: [F; artemis::T], rng: &mut StdRng) -> Vec<F> {
    let mut w = F::zero_vec(SIZE);
    assert_eq!(rows.len() % 24, 0);
    assert!((1..=K).contains(&(rows.len() / 24)));
    w[SECRET..SECRET + artemis::T].copy_from_slice(&secret);
    let mut lo = 0;
    for (j, a) in rows.chunks_exact(24).enumerate() {
        let hi = u32::from_le_bytes(a[..4].try_into().unwrap()) as usize;
        let e = u32::from_le_bytes(a[4..8].try_into().unwrap()) as u64;
        let u = i64::from_le_bytes(a[8..16].try_into().unwrap()) as i128;
        let v = u64::from_le_bytes(a[16..24].try_into().unwrap());
        assert!(hi > lo && hi <= N && e <= 1 && v < F::ORDER_U64);
        let m = hi - lo;
        let d = u * u - (m - 1) as i128 * v as i128;
        let mut set = |start: usize, end: usize, mut x: u64| {
            for i in start..end {
                w[i * K + j] = F::new(x & ((1 << WIDTHS[i]) - 1));
                x >>= WIDTHS[i];
            }
            assert_eq!(x, 0);
        };
        set(0, 1, m as u64);
        set(1, 4, (u + e as i128 * SHIFT as i128).try_into().unwrap());
        set(4, 8, d.try_into().unwrap());
        w[EX + j] = F::new(e);
        w[V + j] = F::new(v);

        lo = hi;
    }
    assert_eq!(lo, N);
    for i in 0..8 {
        let start = FREQ + OFF[WIDTHS[i] - 10];
        for j in 0..K {
            let k = w[i * K + j].as_canonical_u64() as usize;
            w[start + k] += F::ONE;
        }
    }
    #[cfg(feature = "compact")]
    let mask_end = packed::END;
    #[cfg(not(feature = "compact"))]
    let mask_end = TAIL + 32 * 256;
    for x in &mut w[AUX..mask_end] {
        *x = rng.random()
    }
    w
}
pub fn ext(w: &[F], offset: usize, j: usize) -> E {
    E::from_basis_coefficients_fn(|k| w[offset + k * K + j])
}
fn put(w: &mut [F], offset: usize, j: usize, v: E) {
    for (k, &x) in digits(&v).iter().enumerate() {
        w[offset + k * K + j] = x;
    }
}

pub fn gaps(ordered: &[u8], s: &database::Statement) -> Vec<i64> {
    ordered
        .par_chunks_exact(DIM)
        .map(|p| database::distance(p, &s.q) as i64 - s.t as i64)
        .collect()
}

pub fn eq(x: &[E]) -> Vec<E> {
    Poly::new_from_point(x, E::ONE).as_slice().to_vec()
}
pub fn at(x: &[E], i: usize) -> E {
    x.iter()
        .rev()
        .enumerate()
        .map(|(k, &r)| if i >> k & 1 == 1 { r } else { E::ONE - r })
        .product()
}
pub fn powers(r: E, n: usize) -> Vec<E> {
    let mut a = E::ONE;
    (0..n)
        .map(|_| {
            let b = a;
            a *= r;
            b
        })
        .collect()
}
pub fn jumps(r: E) -> Vec<E> {
    let mut a = powers(r, K);
    for j in 0..K - 1 {
        a[j] = a[j] - a[j + 1];
    }
    a
}
pub struct Table {
    pub hi: Vec<E>,
    pub lt: Vec<E>,
    pub ll: Vec<E>,
}
fn prefix(v: &[E]) -> Vec<E> {
    let mut t = E::ZERO;
    v.iter()
        .map(|&x| {
            let y = t;
            t += x;
            y
        })
        .collect()
}
impl Table {
    pub fn new(x: &[E]) -> Self {
        assert_eq!(x.len(), 20);
        let hi = eq(&x[..10]);
        let lt = prefix(&hi);
        let ll = prefix(&eq(&x[10..]));
        Self { hi, lt, ll }
    }
    pub fn fill(&self, w: &mut [F]) {
        let mut end = 0;
        for j in 0..K {
            end += w[j].as_canonical_u64() as usize;
            assert!(end <= N);
            let (a, b) = (end / TABLE, end % TABLE);
            w[HI + j] = F::new(a as u64);
            w[LO + j] = F::new(b as u64);
            put(w, LT, j, self.lt[a]);
            put(w, EQ, j, self.hi[a]);
            put(w, LL, j, self.ll[b]);
            w[HIST + a] += F::ONE;
            w[HIST + TABLE + b] += F::ONE;
        }
        assert_eq!(end, N);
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
    fn denom(&self, i: usize, a: F, b: E, c: E) -> E {
        self.pole[i] - E::from(a) - self.alpha * (b + self.alpha * c)
    }
    pub fn denominator(&self, w: &[F], i: usize, j: usize) -> E {
        if i >= 2 {
            return self.pole[typ(i)] - E::from(w[(i - 2) * K + j]);
        }
        if i == 0 {
            self.denom(i, w[HI + j], ext(w, LT, j), ext(w, EQ, j))
        } else {
            self.denom(i, w[LO + j], ext(w, LL, j), E::ZERO)
        }
    }
    pub fn table_inv(&self, t: &Table, i: usize) -> Vec<E> {
        let n = if i < 2 { TABLE } else { LENGTHS[i - 2] };
        let d: Vec<_> = (0..n)
            .map(|j| {
                let a = F::new(j as u64);
                match i {
                    0 => self.denom(0, a, t.lt[j], t.hi[j]),
                    1 => self.denom(1, a, t.ll[j], E::ZERO),
                    _ => self.pole[i] - E::from(a),
                }
            })
            .collect();
        assert!(d.iter().all(|&v| v != E::ZERO));
        p3_field::batch_multiplicative_inverse(&d)
    }
    pub fn fill(&self, w: &mut [F]) {
        let inputs = &w[..INV];
        let mut cells = E::zero_vec(INVERSES * K);
        cells
            .par_chunks_mut(4096)
            .enumerate()
            .for_each(|(chunk, a)| {
                let i = chunk * 4096 / K;
                let start = chunk * 4096 % K;
                let d: Vec<_> = (start..start + a.len())
                    .map(|j| {
                        #[cfg(feature = "compact")]
                        {
                            (0..packed::WIDTH).fold(E::ONE, |v, c| {
                                v * self.denominator(inputs, i * packed::WIDTH + c, j)
                            })
                        }
                        #[cfg(not(feature = "compact"))]
                        self.denominator(inputs, i, j)
                    })
                    .collect();
                assert!(d.iter().all(|&v| v != E::ZERO));
                a.copy_from_slice(&p3_field::batch_multiplicative_inverse(&d));
            });
        for (i, row) in cells.chunks_exact(K).enumerate() {
            for (j, &val) in row.iter().enumerate() {
                put(w, INV + i * 3 * K, j, val);
            }
        }
    }
}
