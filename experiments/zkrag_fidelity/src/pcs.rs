// Appendix I.2, I.4. Separate PST commitments and additive hiding openings.
use super::*;
use rand_chacha::ChaCha20Rng;
use std::{cell::RefCell, collections::BTreeMap};

pub struct Keys {
    pub binding: [u8; 32],
    pub entry: usize,
    pub height: usize,
    pub h: P,
    pub s: Vec<Q>,
    pub power: Vec<Vec<P>>,
    pub tau: Q,
    pub u: Q,
    pub zu: Q,
    pub x: P,
    pub u1: P,
    pub z: P,
    pub lag: Vec<P>,
    pub small: Vec<P>,
    pub t1: Vec<P>,
    pub t2: Vec<Q>,
    pub sk: Option<Secret>,
}
pub struct Secret {
    pub pst: Vec<Vec<P>>,
    pub masks: Vec<F>,
    pub file: File,
}
impl Keys {
    pub fn load(dir: &str, prove: bool) -> Self {
        let raw = fsbytes(&format!("{dir}/setup.vk"));
        let mut r = &raw[..];
        let head = ints(&r[..12]);
        r = &r[12..];
        assert_eq!(head, [118296, 4, 1032260]);
        let h = readp(&mut r);
        let (mut s, mut power) = (vec![], vec![]);
        for _ in 0..MAX {
            s.push(readq(&mut r));
            power.push((0..=DEG).map(|_| readp(&mut r)).collect());
        }
        let (tau, u, zu) = (readq(&mut r), readq(&mut r), readq(&mut r));
        let (x, u1, z) = (readp(&mut r), readp(&mut r), readp(&mut r));
        let lag = (0..4).map(|_| readp(&mut r)).collect();
        let (mut t1, mut t2) = (vec![], vec![]);
        for _ in 0..STRIDE - 2 {
            t1.push(readp(&mut r));
            t2.push(readq(&mut r));
        }
        assert_eq!(r.len(), 0);
        let sk = if prove {
            assert_eq!(fsbytes("work/ready"), hash(&raw).as_bytes());
            let mut b = BufReader::new(File::open("work/pst").unwrap());
            let pst = (0..=MAX)
                .map(|j| {
                    (0..(1 << j))
                        .map(|_| P::read_raw_unchecked(&mut b))
                        .collect()
                })
                .collect();
            let mut m = BufReader::new(File::open("work/masks").unwrap());
            let masks = (0..STRIDE - 2).map(|_| readf(&mut m)).collect();
            let file = File::open("work/basis").unwrap();
            assert_eq!(file.metadata().unwrap().len() as usize, N * 64 * STRIDE);
            Some(Secret { pst, masks, file })
        } else {
            None
        };
        let short = fsbytes(&format!("{dir}/short.vk"));
        assert_eq!(short.len(), 256);
        let small = short
            .chunks_exact(64)
            .map(|b| P::from_raw_bytes(b).unwrap())
            .collect();
        Self {
            small,
            binding: Sha256::digest([raw, short].concat()).into(),
            entry: head[0] as usize,
            height: head[1] as usize,
            h,
            s,
            power,
            tau,
            u,
            zu,
            x,
            u1,
            z,
            lag,
            t1,
            t2,
            sk,
        }
    }
}

pub type V = usize;
pub struct Col {
    pub size: usize,
    pub a: Vec<F>,
    pub comm: Option<P>,
    pub mask: Vec<F>,
    pub blind: F,
    pub evals: RefCell<Vec<F>>,
}
pub struct Session<'a> {
    pub key: &'a Keys,
    pub pr: bool,
    pub rng: ChaCha20Rng,
    pub cols: Vec<Col>,
    pub transcript: Sha512,
    pub proof: Vec<u8>,
    pub pos: usize,
    pub stats: BTreeMap<&'static str, f64>,
    pub marks: BTreeMap<&'static str, usize>,
    pub openings: usize,
    pub sums: usize,
    pub logups: usize,
    pub commits: usize,
    pub hybrid_count: usize,
}
pub fn eval(a: &[F], x: F) -> F {
    a.iter().rev().fold(F::ZERO, |s, &y| s * x + y)
}
pub fn quotient(a: &[F], x: F) -> Vec<F> {
    let mut q = vec![F::ZERO; a.len() - 1];
    let mut v = F::ZERO;
    for i in (1..a.len()).rev() {
        v = v * x + a[i];
        q[i - 1] = v;
    }
    q
}
pub fn fold(a: &mut Vec<F>, x: F) {
    for i in 0..a.len() / 2 {
        a[i] = a[2 * i] + (a[2 * i + 1] - a[2 * i]) * x;
    }
    a.truncate(a.len() / 2);
}
impl<'a> Session<'a> {
    pub fn new(key: &'a Keys, statement: &[u8], proof: Option<Vec<u8>>) -> Self {
        let mut tr = Sha512::new();
        tr.update(b"zkRAG-fidelity/SIFT1M/Rust-v1");
        tr.update(key.binding);
        tr.update(statement);
        Self {
            key,
            pr: proof.is_none(),
            rng: ChaCha20Rng::from_rng(OsRng).unwrap(),
            cols: vec![],
            transcript: tr,
            proof: proof.unwrap_or_default(),
            pos: 0,
            stats: BTreeMap::new(),
            marks: BTreeMap::new(),
            openings: 0,
            sums: 0,
            logups: 0,
            commits: 0,
            hybrid_count: 0,
        }
    }
    pub fn mark(&mut self, k: &'static str) {
        if std::env::var_os("ZKRAG_LOG").is_some() {
            eprintln!(
                "{} {k} openings={} bytes={}",
                self.pr, self.openings, self.pos
            );
        }
        self.marks.insert(k, self.pos);
    }
    pub fn elapsed(&mut self, k: &'static str, ts: Instant) {
        *self.stats.entry(k).or_default() += ts.elapsed().as_secs_f64();
    }
    pub fn random(&mut self) -> F {
        if self.pr {
            F::random(&mut self.rng)
        } else {
            F::ZERO
        }
    }
    pub fn randvec(&mut self, n: usize) -> Vec<F> {
        (0..n).map(|_| self.random()).collect()
    }
    pub fn absorb(&mut self, b: &[u8]) {
        self.transcript.update((b.len() as u64).to_le_bytes());
        self.transcript.update(b);
    }
    pub fn coin(&mut self) -> F {
        self.transcript.update(b"challenge");
        let b: [u8; 64] = self.transcript.clone().finalize().into();
        self.transcript.update(b);
        let x = F::from_uniform_bytes(&b);
        assert!(x != F::ZERO && x != F::ONE);
        x
    }
    pub fn coins(&mut self, n: usize) -> Vec<F> {
        (0..n).map(|_| self.coin()).collect()
    }
    pub fn field(&mut self, y: F) -> F {
        let x = if self.pr {
            self.proof.extend(y.to_repr());
            y
        } else {
            readf(&mut &self.proof[self.pos..])
        };
        self.transcript.update([1]);
        self.transcript.update(x.to_repr());
        self.pos += 32;
        x
    }
    pub fn pt(&mut self, p: G1) -> P {
        let q = if self.pr {
            let q = p.to_affine();
            self.proof.extend_from_slice(q.to_bytes().as_ref());
            q
        } else {
            readp(&mut &self.proof[self.pos..])
        };
        self.transcript.update([2]);
        self.transcript.update(q.to_bytes().as_ref());
        self.pos += 32;
        q
    }
    pub fn public(&mut self, n: usize, fun: impl Fn(usize) -> F) -> V {
        let mut a: Vec<_> = (0..n).map(fun).collect();
        a.resize(1 << log(n), F::ZERO);
        self.cols.push(Col {
            size: a.len(),
            a,
            comm: None,
            mask: vec![],
            blind: F::ZERO,
            evals: RefCell::default(),
        });
        self.cols.len() - 1
    }
    pub fn seq(&mut self, n: usize) -> V {
        self.public(n, f)
    }
    pub fn one(&mut self, n: usize) -> V {
        self.public(n, |_| F::ONE)
    }
    pub fn a(&self, v: V, i: usize) -> F {
        self.cols[v].a[i]
    }
    pub fn num(&self, v: V, i: usize) -> usize {
        int(self.a(v, i))
    }
    pub fn size(&self, v: V) -> usize {
        self.cols[v].size
    }
    pub fn hint(&mut self, n: usize, fun: impl Fn(&Self, usize) -> F) -> V {
        let vals = if self.pr {
            (0..n).map(|i| fun(self, i)).collect()
        } else {
            vec![]
        };
        self.commit(n, vals)
    }
    pub fn ints(&mut self, n: usize, b: &[usize]) -> V {
        self.hint(n, |_, i| f(b[i]))
    }
    pub fn commit(&mut self, n: usize, mut a: Vec<F>) -> V {
        let size = 1 << log(n);
        assert!(size <= 1 << MAX);
        let mut mask = vec![F::ZERO; MASK + 2];
        let blind = self.random();
        let mut c = G1::identity();
        if self.pr {
            assert_eq!(a.len(), n);
            a.resize(size, F::ZERO);
            // msk(f,t,last): f + X_last(1-X_last)R(X_last).
            for i in 0..MASK {
                let x = self.random();
                mask[i + 1] += x;
                mask[i + 2] -= x;
            }
            c = ms(&a, &self.key.sk.as_ref().unwrap().pst[log(n)])
                + ms(&mask, &self.key.power[MAX - 1][..mask.len()])
                + self.key.h * blind;
        }
        let comm = Some(self.pt(c));
        self.commits += 1;
        self.cols.push(Col {
            size,
            a,
            comm,
            mask,
            blind,
            evals: RefCell::default(),
        });
        self.cols.len() - 1
    }
    // Hiding evaluation for an additive PCS. Commit to a random polynomial
    // b(X)=sum b_i (X_i-r_i) vanishing at r, then open b+challenge*f.
    // Its PST quotients are b_i+challenge*Q_i. The evaluation remains masked.
    pub fn reveal(&mut self, c: P, blind: F, r: &[F], y: F, qs: &[G1]) {
        let start = MAX - r.len();
        let b = self.randvec(r.len());
        let beta = self.random();
        let mut van = G1::identity();
        if self.pr {
            van = self.key.h * beta;
            for (j, &v) in b.iter().enumerate() {
                van += self.key.power[start + j][1] * v - gm(v * r[j])
            }
        }
        let h = self.pt(van);
        let u = self.coin();
        let blind_open = self.field(beta + u * blind);
        let mut check = Vec::new();
        for (i, &x) in r.iter().enumerate() {
            let pt = self.pt(if self.pr {
                qs[i] * u + gm(b[i])
            } else {
                G1::identity()
            });
            if !self.pr {
                check.push((
                    -G1::from(pt),
                    (self.key.s[start + i] - G2::generator() * x).to_affine(),
                ));
            }
        }
        if !self.pr {
            check.push((
                G1::from(h) + c * u - self.key.h * blind_open - gm(u * y),
                Q::generator(),
            ));
            verify_pair(&check);
        }
        self.openings += 1;
    }
    pub fn open(&mut self, v: V, r: &[F]) -> F {
        assert_eq!(self.size(v), 1 << r.len());
        let Some(c) = self.cols[v].comm else {
            let mut a = self.cols[v].a.clone();
            for &x in r {
                fold(&mut a, x)
            }
            return a[0];
        };
        let last = *r.last().unwrap();
        {
            let mut seen = self.cols[v].evals.borrow_mut();
            assert!(
                seen.len() < MASK && !seen.contains(&last),
                "mask queries exceeded for {v}"
            );
            seen.push(last);
        }
        let blind = self.cols[v].blind;
        let mut qs = vec![];
        let mut y = F::ZERO;
        if self.pr {
            let col = &self.cols[v];
            let mut a = col.a.clone();
            for (i, &x) in r.iter().enumerate() {
                let q: Vec<_> = a.chunks_exact(2).map(|t| t[1] - t[0]).collect();
                let mut w = ms(&q, &self.key.sk.as_ref().unwrap().pst[r.len() - 1 - i]);
                if i + 1 == r.len() {
                    let z = quotient(&col.mask, x);
                    w += ms(&z, &self.key.power[MAX - 1][..z.len()]);
                }
                qs.push(w);
                fold(&mut a, x);
            }
            y = a[0] + eval(&col.mask, last);
        }
        let y = self.field(y);
        self.reveal(c, blind, r, y, &qs);
        y
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn polynomial_identity() {
        let poly: Vec<_> = (0..MASK + 2).map(|i| f(7 * i * i + 39)).collect();
        let x = f(53);
        let q = quotient(&poly, x);
        for point in 0..=MASK + 4 {
            assert_eq!(
                eval(&poly, f(point)) - eval(&poly, x),
                (f(point) - x) * eval(&q, f(point))
            );
        }
        let es: Vec<_> = (0..poly.len()).map(|i| eval(&poly, f(i))).collect();
        assert_eq!(crate::sum::interp(&es, x), eval(&poly, x));
    }
    #[test]
    fn little_endian_tensor_index() {
        for ell in 2..=9 {
            let mut xs: Vec<_> = (0..1 << ell).map(|i| f(13 * i + 10)).collect();
            let r: Vec<_> = (0..ell).map(|i| f(7 * i + 5)).collect();
            let expected: F = eqv(&r).iter().zip(xs.iter()).map(|(a, b)| *a * b).sum();
            for x in r {
                fold(&mut xs, x)
            }
            assert_eq!(xs, vec![expected]);
        }
    }
}
