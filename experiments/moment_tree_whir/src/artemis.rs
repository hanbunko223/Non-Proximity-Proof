//! Moment Tree enrollment and projected record-gap authentication. The six
//! Ristretto/Goldilocks checks follow the masked Moment-WHIR lookup protocol.
use super::*;
use basis::{generators, small_sum};
use curve25519_dalek::{
    ristretto::{CompressedRistretto as Com, RistrettoPoint as P},
    scalar::Scalar as S,
    traits::{MultiscalarMul, VartimeMultiscalarMul},
};
use database::{C, Statement};
use index::{BOX_BLOCKS, BOX_COLS, COLS, KEY_LEN, ROWS, WIDTH};
pub const T: usize = 6;
pub const LANES: usize = 24;
const RANDOM_BITS: u32 = 26;
pub const CELLS: usize = WIDTH * LANES;
const _: () = assert!(
    (SITES as u128) * (moment::GAP as u128) * 255 * (LANES as u128) * (1u128 << (2 * RANDOM_BITS))
        < (1u128 << 109)
);
const DEPTH: usize = WIDTH.ilog2() as usize;
fn compress(p: P) -> D {
    p.compress().to_bytes()
}
fn point(x: D) -> P {
    Com(x).decompress().expect("invalid Ristretto encoding")
}
fn scalar(x: D) -> S {
    Option::from(S::from_canonical_bytes(x)).expect("invalid scalar")
}
fn wide(seed: &[u8]) -> [u8; 64] {
    let mut b = [0; 64];
    b[..32].copy_from_slice(&hash(40, &[DOMAIN, seed]));
    b[32..].copy_from_slice(&hash(41, &[DOMAIN, seed]));
    b
}
fn random(rng: &mut StdRng) -> S {
    S::from_bytes_mod_order_wide(&rng.random::<[u8; 64]>())
}
fn signed(x: i128) -> S {
    if x < 0 {
        -S::from(x.unsigned_abs())
    } else {
        S::from(x as u128)
    }
}
fn reduce(x: D) -> F {
    x.into_iter()
        .rev()
        .fold(F::ZERO, |a, b| a * F::new(256) + F::new(b as u64))
}
fn dot(a: &[S], b: &[S]) -> S {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn msm(g: &[P], s: &[S]) -> P {
    assert_eq!(s.len(), g.len());
    P::vartime_multiscalar_mul(s, g)
}
fn pair(u: P, h: P, a: S, b: S) -> P {
    P::multiscalar_mul([a, b], [u, h])
}
fn offset(s: &Statement) -> i64 {
    database::distance(&s.q, &[0; 128]) as i64 - s.t as i64
}
pub struct Key {
    pub roots: [D; 2],
    gens: Vec<P>,
    // As in Moment-WHIR, decode the fixed public points during verifier setup.
    table: Vec<P>,
    blind: Vec<u8>,
    one: P,
    last: P,
}
fn entry(data: &[u8], i: usize) -> D {
    data[32 * i..][..32].try_into().unwrap()
}
fn selected(block: usize, d: usize, q: &[u8]) -> usize {
    block * COLS + d * 256 + q[d] as usize
}
impl Key {
    pub fn read(vk: &Path, private: Option<&Path>) -> Self {
        let bytes = fs::read(vk).unwrap();
        let d: D = Sha256::digest(&bytes).into();
        assert_eq!(database::hex(&d), database::CF);
        assert_eq!(bytes.len(), 64 + KEY_LEN * 32);
        let answer = entry(&bytes, 0);
        if let Some(d) = private {
            assert_eq!(
                entry(&bytes, 1),
                entry(&fs::read(d.join("tree.bin")).unwrap(), 1)
            );
        }
        let gens = generators();
        let one: P = gens[..WIDTH].iter().sum();
        let last: P = gens[..N % WIDTH].iter().sum();
        let blind = if let Some(dir) = private {
            let b = fs::read(dir.join("blind")).unwrap();
            assert_eq!(b.len(), 32 * KEY_LEN);
            b
        } else {
            vec![]
        };
        let table = if private.is_none() {
            bytes[64..]
                .par_chunks_exact(32)
                .map(|b| point(b.try_into().unwrap()))
                .collect()
        } else {
            vec![]
        };
        Self {
            roots: [answer, d],
            gens,
            table,
            blind,
            one,
            last,
        }
    }
    fn h(&self) -> P {
        self.gens[WIDTH]
    }
    fn u(&self) -> P {
        self.gens[WIDTH + 1]
    }
    fn commitments(&self, s: &Statement) -> Vec<P> {
        let get = |i: usize| self.table[i];
        let coeffs: Vec<u32> = s.q.iter().map(|&x| 2 * x as u32).collect();
        let bias = signed(offset(s) as i128);
        let (full, last) = (self.one * bias, self.last * bias);
        let cut = self.one * S::from(s.t);
        (0..ROWS)
            .into_par_iter()
            .map(|i| {
                if i < BOX_BLOCKS {
                    (0..128).map(|d| get(selected(i, d, &s.q))).sum::<P>() - cut
                } else {
                    let j = BOX_COLS + (i - BOX_BLOCKS) * C;
                    let bases: Vec<P> = (0..128).map(|d| get(j + d)).collect();
                    get(j + 128) - small_sum(&coeffs, &bases, 9)
                        + if i == ROWS - 1 { last } else { full }
                }
            })
            .collect()
    }
    fn project_blinds(&self, s: &Statement) -> Vec<S> {
        let get = |i| scalar(entry(&self.blind, i));
        (0..ROWS)
            .into_par_iter()
            .map(|i| {
                if i < BOX_BLOCKS {
                    (0..128).map(|d| get(selected(i, d, &s.q))).sum()
                } else {
                    let j = BOX_COLS + (i - BOX_BLOCKS) * C;
                    get(j + 128)
                        - (0..128)
                            .map(|d| get(j + d) * S::from(2 * s.q[d] as u64))
                            .sum::<S>()
                }
            })
            .collect()
    }
}
#[derive(Serialize, Deserialize, Clone)]
pub struct Proof {
    pub masks: [D; T],
    pub announce: [D; T],
    pub responses: [[D; 2]; T],
    pub values: [D; T],
    pub rounds: Vec<[[D; 2]; T]>,
    pub finish: [D; T],
    pub z: [[D; 2]; T],
}
// R is uniform on [2^110, 2^110 + 2^248). All honest projections have
// |D| < 2^109. Keep exactly the same interval of B=R+D for every projection.
// Compare canonical little-endian integers without field reduction.
fn in_common_interval(b: &D) -> bool {
    let lo = S::from(3u128 << 109).to_bytes();
    let mut hi = S::from(1u128 << 109).to_bytes();
    hi[31] = 1;
    b.iter().rev().ge(lo.iter().rev()) && b.iter().rev().lt(hi.iter().rev())
}
impl Proof {
    pub fn supported(&self) -> bool {
        self.values.iter().all(in_common_interval)
    }
}
struct Fs(D);
impl Fs {
    fn new(ch: &mut Ch) -> Self {
        let mut data = vec![];
        for _ in 0..2 {
            for x in digits(&sample(ch)) {
                data.extend(x.as_canonical_u64().to_le_bytes());
            }
        }
        Self(hash(61, &[DOMAIN, &data]))
    }
    fn mix<A: Serialize>(&mut self, tag: u8, m: &A) {
        self.0 = hash(tag, &[&self.0, &bincode::serialize(m).unwrap()]);
    }
    fn coin<A: Serialize>(&mut self, tag: u8, m: &A) -> S {
        self.mix(tag, m);
        let x = S::from_bytes_mod_order_wide(&wide(&self.0));
        assert_ne!(x, S::ZERO);
        x
    }
    fn rank(&self) -> Vec<Rank> {
        (0..T)
            .map(|i| {
                let mut a = vec![];
                for j in 0..(LANES + WIDTH).div_ceil(8) {
                    let b = hash(63, &[&self.0, &[i as u8], &(j as u32).to_le_bytes()]);
                    a.extend(b.chunks_exact(4).map(|x| {
                        u32::from_le_bytes(x.try_into().unwrap()) & ((1 << RANDOM_BITS) - 1)
                    }));
                }
                Rank {
                    r: a[..LANES].to_vec(),
                    c: a[LANES..LANES + WIDTH].to_vec(),
                }
            })
            .collect()
    }
}
struct Rank {
    r: Vec<u32>,
    c: Vec<u32>,
}

/// chi of the nine high variables, expanded into 24 byte digits.
pub struct Projection(Vec<[u8; LANES]>);
impl Projection {
    pub fn new(path: &[E]) -> Self {
        assert_eq!(path.len(), 21);
        let hi = Poly::new_from_point(&path[..9], E::ONE);
        Self(
            hi.as_slice()[..ROWS]
                .iter()
                .map(|x| {
                    let mut d = [0u8; LANES];
                    for (chunk, c) in d.chunks_exact_mut(8).zip(digits(x)) {
                        chunk.copy_from_slice(&c.as_canonical_u64().to_le_bytes());
                    }
                    d
                })
                .collect(),
        )
    }
    pub fn write(&self, g: &[i64], out: &mut [F]) {
        assert_eq!(g.len(), SITES);
        assert_eq!(out.len(), CELLS);
        out.par_chunks_mut(WIDTH)
            .enumerate()
            .for_each(|(d, plane)| {
                let mut tmp = vec![0i64; WIDTH];
                for (a, block) in self.0.iter().zip(g.chunks(WIDTH)) {
                    for (x, &gap) in tmp.iter_mut().zip(block) {
                        *x += a[d] as i64 * gap;
                    }
                }
                for (y, x) in plane.iter_mut().zip(tmp) {
                    *y = if x < 0 {
                        -F::new(x.unsigned_abs())
                    } else {
                        F::new(x as u64)
                    };
                }
            });
    }
}
impl Rank {
    fn left(&self, proj: &Projection) -> Vec<S> {
        proj.0
            .iter()
            .map(|row| {
                S::from(
                    row.iter()
                        .zip(&self.r)
                        .map(|(&b, &r)| b as u64 * r as u64)
                        .sum::<u64>(),
                )
            })
            .collect()
    }
    fn right(&self) -> Vec<S> {
        self.c.iter().map(|&x| S::from(x)).collect()
    }
    fn projected(&self, z: &[i64]) -> (Vec<S>, i128) {
        let mut cols = vec![0i128; WIDTH];
        for (&a, row) in self.r.iter().zip(z.chunks_exact(WIDTH)) {
            for (x, &v) in cols.iter_mut().zip(row) {
                *x += a as i128 * v as i128;
            }
        }
        let t = cols
            .iter()
            .zip(&self.c)
            .map(|(&x, &v)| x * v as i128)
            .sum::<i128>();
        assert!(t.unsigned_abs() < 1 << 109);
        (cols.into_iter().map(signed).collect(), t)
    }
}
pub struct Secret {
    m: [S; T],
    b: [S; T],
}
impl Secret {
    pub fn draw(rng: &mut StdRng) -> Self {
        // A uniform 248-bit integer plus a public offset. No honest wrap modulo l.
        let m = std::array::from_fn(|_| {
            let mut d: D = rng.random();
            d[31] = 0;
            scalar(d) + S::from(1u128 << 110)
        });
        let b = std::array::from_fn(|_| random(rng));
        Self { m, b }
    }
    pub fn tail(&self) -> [F; T] {
        std::array::from_fn(|j| reduce(self.m[j].to_bytes()))
    }
}
pub struct Weights {
    rank: Vec<Rank>,
    coeffs: [E; T],
    target: E,
}
impl Weights {
    fn new(ch: &mut Ch, rank: Vec<Rank>, p: &Proof) -> Self {
        bind_bytes(ch, 70, &bincode::serialize(p).unwrap());
        let rho = sample(ch);
        let mut x = E::ONE;
        let coeffs = std::array::from_fn(|_| {
            let c = x;
            x *= rho;
            c
        });
        let mut target = E::ZERO;
        for j in 0..T {
            assert!(p.values[j][31] < 2);
            target += coeffs[j] * reduce(p.values[j]);
        }
        Self {
            rank,
            coeffs,
            target,
        }
    }
    pub fn dense(&self) -> (Vec<E>, E) {
        let mut v = E::zero_vec(CELLS + T);
        v[..CELLS]
            .par_chunks_mut(WIDTH)
            .enumerate()
            .for_each(|(d, plane)| {
                for (r, a) in self.rank.iter().zip(self.coeffs) {
                    let k = a * F::new(r.r[d] as u64);
                    for (x, &c) in plane.iter_mut().zip(&r.c) {
                        *x += k * F::new(c as u64);
                    }
                }
            });
        v[CELLS..].copy_from_slice(&self.coeffs);
        (v, self.target)
    }
    fn claim(self) -> database::CodeCheck {
        database::CodeCheck {
            rhs: self.target,

            ipa: Some(self),
        }
    }
}
fn rands(rng: &mut StdRng) -> [[S; 2]; T] {
    std::array::from_fn(|_| [random(rng), random(rng)])
}
struct RoundWitness {
    z: Vec<S>,
    v: Vec<S>,
    blind: S,
}
fn cross(x: &[S], b: &[P], c: &[S], key: &Key, blind: S) -> D {
    compress(msm(b, x) + pair(key.u(), key.h(), -dot(x, c), blind))
}
fn fold(a: &mut Vec<S>, x: S) {
    let n = a.len() / 2;
    let (l, r) = a.split_at_mut(n);
    for (i, j) in l.iter_mut().zip(r) {
        *i += x * *j;
    }
    a.truncate(n)
}
// For each probe, prove Q=<z,G>-<z,v>U+bH. Fold G with the same inverse
// challenge as v. Independent blinders hide both cross terms in every round.
pub fn prove(
    ch: &mut Ch,
    key: &Key,
    s: &Statement,
    z: &[F],
    projection: &Projection,
    a: Secret,
    rng: &mut StdRng,
) -> (Proof, (Vec<E>, E)) {
    let mut fs = Fs::new(ch);
    let h = key.h();
    let u = key.u();
    let randomizers = rands(rng);
    let masks = std::array::from_fn(|j| compress(pair(u, h, a.m[j], a.b[j])));
    let announce =
        std::array::from_fn(|j| compress(pair(u, h, randomizers[j][0], randomizers[j][1])));
    let e = fs.coin(62, &(masks, announce));
    let responses = std::array::from_fn(|j| {
        [
            (randomizers[j][0] + e * a.m[j]).to_bytes(),
            (randomizers[j][1] + e * a.b[j]).to_bytes(),
        ]
    });
    fs.mix(64, &responses);
    let rank = fs.rank();
    let blind = key.project_blinds(s);
    let g: Vec<i64> = z[..CELLS]
        .iter()
        .map(|x| {
            let x = x.as_canonical_u64();
            let y = if x > F::ORDER_U64 / 2 {
                -((F::ORDER_U64 - x) as i64)
            } else {
                x as i64
            };
            assert!(y.unsigned_abs() <= ROWS as u64 * 255 * moment::GAP);
            y
        })
        .collect();
    let pairs: Vec<_> = rank.par_iter().map(|r| r.projected(&g)).collect();
    let values = std::array::from_fn(|j| (signed(pairs[j].1) + a.m[j]).to_bytes());
    fs.mix(65, &values);
    let mut w: Vec<_> = pairs
        .into_iter()
        .enumerate()
        .map(|(j, (z, _))| RoundWitness {
            z,
            v: rank[j].right(),
            blind: dot(&blind, &rank[j].left(projection)) + a.b[j],
        })
        .collect();
    let mut bases = key.gens[..WIDTH].to_vec();
    let mut rounds = vec![];
    for _ in 0..DEPTH {
        let n = bases.len() / 2;
        let coins = rands(rng);
        let crosses: Vec<_> = (0..2 * T)
            .into_par_iter()
            .map(|j| {
                let i = j / 2;
                let d = j % 2;
                let r = &w[i];
                let l = d * n;
                let k = (1 - d) * n;
                cross(
                    &r.z[l..l + n],
                    &bases[k..k + n],
                    &r.v[k..k + n],
                    key,
                    coins[i][d],
                )
            })
            .collect();
        let terms = std::array::from_fn(|j| [crosses[2 * j], crosses[2 * j + 1]]);
        let x = fs.coin(66, &terms);
        let y = x.invert();
        rounds.push(terms);
        let (l, r) = bases.split_at_mut(n);
        l.par_iter_mut()
            .zip(r.par_iter())
            .for_each(|(g, b)| *g += y * b);
        bases.truncate(n);
        w.par_iter_mut().zip(&coins).for_each(|(row, c)| {
            fold(&mut row.z, x);
            fold(&mut row.v, y);
            row.blind += y * c[0] + x * c[1];
        });
    }
    let rand = rands(rng);
    let finish = std::array::from_fn(|j| {
        compress(pair(bases[0] - u * w[j].v[0], h, rand[j][0], rand[j][1]))
    });
    let e = fs.coin(67, &finish);
    let z = std::array::from_fn(|j| {
        [
            (rand[j][0] + e * w[j].z[0]).to_bytes(),
            (rand[j][1] + e * w[j].blind).to_bytes(),
        ]
    });
    let p = Proof {
        masks,
        announce,
        responses,
        values,
        rounds,
        finish,
        z,
    };
    let weights = Weights::new(ch, rank, &p);
    (p, weights.dense())
}
pub fn verify(
    ch: &mut Ch,
    key: &Key,
    s: &Statement,
    p: &Proof,
    projection: &Projection,
) -> database::CodeCheck {
    assert_eq!(p.rounds.len(), DEPTH);
    assert!(p.supported());
    let mut fs = Fs::new(ch);
    let u = key.u();
    let h = key.h();
    let e = fs.coin(62, &(p.masks, p.announce));
    for j in 0..T {
        let [z, b] = p.responses[j];
        assert!(pair(u, h, scalar(z), scalar(b)) == point(p.announce[j]) + point(p.masks[j]) * e);
    }
    fs.mix(64, &p.responses);
    let rank = fs.rank();
    fs.mix(65, &p.values);
    let pub_gaps = key.commitments(s);
    let mut q: Vec<_> = rank
        .par_iter()
        .enumerate()
        .map(|(j, r)| {
            msm(&pub_gaps, &r.left(projection)) + point(p.masks[j]) - scalar(p.values[j]) * u
        })
        .collect();
    let mut fold_eval = vec![S::ONE];
    for terms in &p.rounds {
        let x = fs.coin(66, terms);
        let y = x.invert();
        fold_eval = fold_eval.into_iter().flat_map(|c| [c, c * y]).collect();
        for j in 0..T {
            q[j] += pair(point(terms[j][0]), point(terms[j][1]), y, x);
        }
    }
    let base = msm(&key.gens[..WIDTH], &fold_eval);
    let e = fs.coin(67, &p.finish);
    (0..T).into_par_iter().for_each(|j| {
        let v = dot(&fold_eval, &rank[j].right());
        let [a, b] = p.z[j];
        assert!(pair(base - u * v, h, scalar(a), scalar(b)) == point(p.finish[j]) + e * q[j]);
    });
    Weights::new(ch, rank, p).claim()
}
