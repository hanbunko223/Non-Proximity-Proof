//! Two short-lived salted RS views. One pins the interval claims and first
//! sumcheck masks. The other fixes both lookup columns and multiplicities.
use super::*;
use moment::{AUX, CSIZE, FREQ, HI, HIST, TABLE};
use p3_field::TwoAdicField;
const LANE_LOG: usize = LG - 9;
pub const LANES: usize = 1 << LANE_LOG;
pub const HEIGHT: usize = 65536;
const TAIL: usize = 256;
pub const Q: usize = 120;
#[derive(Clone, Copy)]
pub enum Kind {
    Interval,
    Lookup,
}
impl Kind {
    fn lanes(self) -> usize {
        match self {
            Self::Interval => LANES,
            Self::Lookup => LANES,
        }
    }
    pub fn tail(self) -> usize {
        match self {
            Self::Interval => moment::SALT,
            Self::Lookup => moment::TAIL,
        }
    }
    fn data(self) -> usize {
        match self {
            Self::Interval => FREQ + CSIZE + 512,
            Self::Lookup => 24 * K + 2 * TABLE,
        }
    }
}
#[derive(Serialize, Deserialize, Clone)]
pub struct Sample {
    pub values: Vec<Vec<u64>>,
    pub salts: Vec<D>,
    pub siblings: Vec<D>,
}
pub struct Early {
    pub root: D,
    tree: Vec<D>,
    salt: Vec<D>,
    words: Vec<Vec<u64>>,
    kind: Kind,
}
fn digest(i: usize, s: &D, v: &[u64]) -> D {
    let mut bytes = vec![0; 8 * v.len()];
    for (b, x) in bytes.chunks_exact_mut(8).zip(v) {
        b.copy_from_slice(&x.to_le_bytes())
    }
    database::leaf(101, i, s, &bytes)
}
pub fn commit(w: &[F], kind: Kind, rng: &mut StdRng) -> Early {
    let lanes = kind.lanes();
    let data = kind.data();
    assert_eq!(data % lanes, 0);
    let step = data / lanes;
    assert!(5 * (step + TAIL) < HEIGHT);
    let coefficients: Vec<F> = match kind {
        Kind::Interval => {
            let mut a = w[..FREQ + CSIZE].to_vec();
            // Fix both terminal pads and all cubic mask coefficients before r.
            a.extend_from_slice(&w[AUX..AUX + 512]);
            a
        }
        Kind::Lookup => w[HI..HIST + 2 * TABLE].to_vec(),
    };
    assert_eq!(coefficients.len(), data);
    let cols: Vec<_> = (0..lanes)
        .into_par_iter()
        .map(|j| {
            let mut v = F::zero_vec(HEIGHT);
            for i in 0..step {
                v[i] = coefficients[i * lanes + j];
            }
            for i in 0..TAIL {
                v[step + i] = w[kind.tail() + lanes * i + j];
            }
            Dft::default().dft(v)
        })
        .collect();
    let words: Vec<Vec<u64>> = (0..HEIGHT)
        .into_par_iter()
        .map(|i| cols.iter().map(|c| c[i].as_canonical_u64()).collect())
        .collect();
    let salt: Vec<D> = (0..HEIGHT).map(|_| rng.random()).collect();
    let mut tree = vec![[0; 32]; HEIGHT * 2];
    tree[HEIGHT..]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, x)| *x = digest(i, &salt[i], &words[i]));
    let mut n = HEIGHT;
    while n > 1 {
        let (a, b) = tree.split_at_mut(n);
        a[n / 2..]
            .par_iter_mut()
            .enumerate()
            .for_each(|(j, x)| *x = hash(102, &[&b[j * 2], &b[j * 2 + 1]]));
        n /= 2;
    }
    Early {
        root: tree[1],
        tree,
        salt,
        words,
        kind,
    }
}
fn positions(ch: &mut Ch) -> Vec<usize> {
    let mut a: Vec<_> = (0..Q).map(|_| ch.sample_bits(16)).collect();
    a.sort_unstable();
    a.dedup();
    a
}
impl Early {
    pub fn open(self, ch: &mut Ch) -> (Sample, Probe) {
        let ids = positions(ch);
        let mut siblings = vec![];
        let mut level: Vec<_> = ids.iter().map(|&i| i + HEIGHT).collect();
        while level[0] > 1 {
            for &i in &level {
                if level.binary_search(&(i ^ 1)).is_err() {
                    siblings.push(self.tree[i ^ 1])
                }
            }
            for i in &mut level {
                *i /= 2
            }
            level.dedup();
        }
        let p = Sample {
            values: ids.iter().map(|&i| self.words[i].clone()).collect(),
            salts: ids.iter().map(|&i| self.salt[i]).collect(),
            siblings,
        };
        let z = probe(ch, &p, ids, self.kind);
        (p, z)
    }
}
pub fn verify(ch: &mut Ch, root: D, p: &Sample, kind: Kind) -> Probe {
    let ids = positions(ch);
    assert_eq!(ids.len(), p.values.len());
    assert_eq!(ids.len(), p.salts.len());
    let mut level: Vec<_> = ids
        .iter()
        .enumerate()
        .map(|(k, &i)| (i + HEIGHT, digest(i, &p.salts[k], &p.values[k])))
        .collect();
    let mut paths = p.siblings.iter();
    while level[0].0 > 1 {
        let mut next = vec![];
        let mut a = level.into_iter().peekable();
        while let Some((i, v)) = a.next() {
            let (l, r) = if i & 1 == 1 {
                (*paths.next().unwrap(), v)
            } else if a.peek().is_some_and(|x| x.0 == i + 1) {
                (v, a.next().unwrap().1)
            } else {
                (v, *paths.next().unwrap())
            };
            next.push((i >> 1, hash(102, &[&l, &r])));
        }
        level = next;
    }
    assert_eq!(level, vec![(1, root)]);
    assert!(paths.next().is_none());
    probe(ch, p, ids, kind)
}
#[derive(Clone)]
pub struct Probe {
    ids: Vec<usize>,
    kind: Kind,
    coef: Vec<E>,
    lane: Vec<E>,
    pub rhs: E,
}
fn probe(ch: &mut Ch, p: &Sample, ids: Vec<usize>, kind: Kind) -> Probe {
    bind_bytes(ch, 103, &bincode::serialize(p).unwrap());
    let mut x = E::ONE;
    let a = sample(ch);
    let b = sample(ch);
    let lane: Vec<_> = (0..kind.lanes())
        .map(|_| {
            let y = x;
            x *= a;
            y
        })
        .collect();
    x = E::ONE;
    let mut rhs = E::ZERO;
    let mut coef = vec![];
    for row in &p.values {
        assert_eq!(row.len(), kind.lanes());
        for (&v, &t) in row.iter().zip(&lane) {
            assert!(v < F::ORDER_U64);
            rhs += x * t * F::new(v);
        }
        coef.push(x);
        x *= b;
    }
    Probe {
        ids,
        kind,
        coef,
        lane,
        rhs,
    }
}
impl Probe {
    // Transposed evaluation map for the prover.
    pub fn dense(&self) -> (Vec<E>, Vec<E>) {
        let step = self.kind.data() / self.kind.lanes();
        let mut s = E::zero_vec(HEIGHT);
        for (&i, &c) in self.ids.iter().zip(&self.coef) {
            s[i] += c
        }
        let f: Vec<_> = (0..3)
            .into_par_iter()
            .map(|j| Dft::default().dft(s.iter().map(|x| digits(x)[j]).collect()))
            .collect();
        let f: Vec<_> = (0..step + TAIL)
            .map(|i| E::from_basis_coefficients_fn(|j| f[j][i]))
            .collect();
        let part = |i: usize, n: usize| {
            let mut v = E::zero_vec(n * LANES);
            v.par_chunks_mut(LANES).enumerate().for_each(|(k, row)| {
                for (y, &a) in row.iter_mut().zip(&self.lane) {
                    *y = f[k + i] * a;
                }
            });
            v
        };
        (part(0, step), part(step, TAIL))
    }
}
impl Probe {
    // Stripes use the low bits for the lane. Evaluate each aligned
    // segment geometrically, with the same exponent offset as in the FFT.
    pub fn at(&self, x: &[E]) -> E {
        use moment::{LOG, at, eq};
        let lane = eq(&x[LOG - LANE_LOG..])
            .iter()
            .zip(&self.lane)
            .map(|(&a, &b)| a * b)
            .sum::<E>();
        let mut blocks = Vec::new();
        let mut cursor: usize = 0;
        let mut add = |mut start: usize, mut n: usize| {
            while n > 0 {
                let k = start.trailing_zeros().min(n.ilog2()) as usize;
                assert!(k >= LANE_LOG);
                blocks.push((k, cursor >> LANE_LOG, at(&x[..LOG - k], start >> k)));
                cursor += 1 << k;
                start += 1 << k;
                n -= 1 << k;
            }
        };
        match self.kind {
            Kind::Interval => {
                add(0, FREQ + CSIZE);
                add(AUX, 512);
            }
            Kind::Lookup => add(HI, 24 * K + 2 * TABLE),
        }
        add(self.kind.tail(), LANES * TAIL);
        assert_eq!(cursor, self.kind.data() + LANES * TAIL);
        let omega = F::two_adic_generator(16);
        self.ids
            .iter()
            .zip(&self.coef)
            .map(|(&i, &coeff)| {
                let root = omega.exp_u64(i as u64);
                let mut power = root;
                let mut low = [E::ONE; LOG + 1];
                for k in LANE_LOG + 1..=LOG {
                    low[k] = low[k - 1] * (E::ONE - x[LOG - k] + x[LOG - k] * power);
                    power = power.square();
                }
                let total = blocks
                    .iter()
                    .map(|&(k, off, b)| b * low[k] * root.exp_u64(off as u64))
                    .sum::<E>();
                coeff * total
            })
            .sum::<E>()
            * lane
    }
}
