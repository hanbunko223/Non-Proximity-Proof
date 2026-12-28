//! Two masked sumchecks. Cubic before lookup, quadratic after the PCS cap.
use super::*;
use moment::*;

pub struct Cubic {
    pub r: E,
    pub nu: E,
}
impl Cubic {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            r: sample(ch),
            nu: sample(ch),
        }
    }
    pub fn prove(&self, ch: &mut Ch, w: &[F], gaps: &[i64]) -> (Transcript, Trace) {
        let mut a = E::zero_vec(W);
        let mut b = E::zero_vec(W);
        b[..N].par_iter_mut().zip(gaps).for_each(|(x, &d)| {
            *x = E::from(if d < 0 {
                -F::new(d.unsigned_abs())
            } else {
                F::new(d as u64)
            });
        });
        let mut start = 0;
        let mut t = E::ONE;
        let mut l = E::ZERO;
        for j in 0..K {
            let [m, u, v, _, _] = row(w, j);
            let end = start + m.as_canonical_u64() as usize;
            a[start..end].fill(t);
            l += t * (self.nu * u + v);
            start = end;
            t *= self.r;
        }
        assert_eq!(start, N);
        a[N] = read_e(&w[AUX..]);
        b[N + 1] = read_e(&w[AUX + 3..]);
        run(ch, w, a, b, l, Some(self.nu))
    }
}

pub struct Quad {
    pub t: E,
    pub exc: E,
    pub dy: E,
    #[cfg(not(feature = "compact"))]
    pub inv: [E; SLOTS],
    #[cfg(not(feature = "compact"))]
    pub s: E,
}
impl Quad {
    pub fn draw(ch: &mut Ch) -> Self {
        #[cfg(not(feature = "compact"))]
        let [t, exc, dy, s] = std::array::from_fn(|_| sample(ch));
        #[cfg(feature = "compact")]
        let [t, exc, dy] = std::array::from_fn(|_| sample(ch));
        Self {
            t,
            exc,
            dy,
            #[cfg(not(feature = "compact"))]
            inv: std::array::from_fn(|_| sample(ch)),
            #[cfg(not(feature = "compact"))]
            s,
        }
    }
    pub fn prove(
        &self,
        ch: &mut Ch,
        w: &[F],
        h: usize,
        #[cfg(not(feature = "compact"))] lookup: &Lookup,
        r: E,
        y: E,
        x: &[E],
    ) -> (Transcript, Trace) {
        let mut a = E::zero_vec(QSIZE);
        let mut b = E::zero_vec(QSIZE);
        let scale = powers(self.t, K);
        let shift = self.t.exp_u64(K as u64);
        let d = jumps(r);
        #[cfg(not(feature = "compact"))]
        let inv_weights = powers(self.s, K);
        let mut l = self.exc * F::new(h as u64) + self.dy * (y - at(x, N) * read_e(&w[AUX..]));
        for j in 0..K {
            let i = K + j;
            let [m, u, v, slack, e] = row(w, j);
            let t = shift * scale[j];
            a[j] = e.into();
            b[j] = scale[j] * (e - F::ONE);
            a[i] = u.into();
            b[i] = t * u;
            a[i + K] = (m - F::ONE).into();
            b[i + K] = -t * v;
            a[i + 2 * K] = e.into();
            b[i + 2 * K] = self.exc * m;
            a[i + 3 * K] = ext(w, EQ, j);
            b[i + 3 * K] = self.dy * d[j] * ext(w, LL, j);
            l += t * slack - self.dy * d[j] * ext(w, LT, j);
            #[cfg(not(feature = "compact"))]
            for c in 0..SLOTS {
                let weight = self.inv[c] * inv_weights[j];
                let k = i + (4 + c) * K;
                a[k] = ext(w, INV + c * 3 * K, j);
                b[k] = weight * lookup.denominator(w, c, j);
                l += weight;
            }
        }
        a[QSIZE - 2] = read_e(&w[Q_PAD..]);
        b[QSIZE - 1] = read_e(&w[Q_PAD + 3..]);
        run(ch, w, a, b, l, None)
    }
}
#[cfg(not(feature = "compact"))]
const _: () = assert!((5 + SLOTS) * K < QSIZE - 2);
#[cfg(feature = "compact")]
const _: () = assert!(5 * K < QSIZE - 2);
#[derive(Serialize, Deserialize, Clone)]
pub struct Transcript {
    pub total: E,
    pub rounds: Vec<Vec<E>>,
    pub terminal: Vec<E>,
}
pub(super) fn poly(g: &[E], x: E) -> E {
    g.iter().rev().fold(E::ZERO, |a, &b| a * x + b)
}
pub(super) fn sum(g: &[E]) -> E {
    g[0] + g.iter().copied().sum::<E>()
}
pub(super) fn mask(w: &[F], start: usize, n: usize) -> Vec<E> {
    (0..n).map(|i| read_e(&w[start + 3 * i..])).collect()
}
pub(super) fn next(ch: &mut Ch, m: &[E], s: E) -> (E, E) {
    for &x in m {
        send(ch, x)
    }
    let r = sample(ch);
    let mut g = vec![m[0], s - m[0] - m.iter().copied().sum::<E>()];
    g.extend(&m[1..]);
    (r, poly(&g, r))
}
fn fold(v: &mut Vec<E>, r: E) {
    let n = v.len() / 2;
    let (l, h) = v.split_at_mut(n);
    l.par_iter_mut()
        .zip(h.par_iter())
        .for_each(|(a, &b)| *a += (b - *a) * r);
    v.truncate(n);
}
pub struct Trace {
    pub path: Vec<E>,
    pub last: E,
}
fn run(
    ch: &mut Ch,
    w: &[F],
    mut a: Vec<E>,
    mut b: Vec<E>,
    l: E,
    nu: Option<E>,
) -> (Transcript, Trace) {
    let cubic = nu.is_some();
    let (depth, off, nc) = if cubic {
        (20, C_MASK, 4)
    } else {
        (QLOG, Q_MASK, 3)
    };
    let masks: Vec<_> = (0..depth).map(|i| mask(w, off + 3 * nc * i, nc)).collect();
    let mut pending = masks.iter().map(|g| sum(g)).sum::<E>();
    let total = l + pending * F::new((a.len() / 2) as u64);
    send(ch, total);
    let mut t = total;
    let mut sofar = E::ZERO;
    let mut path = vec![];
    let mut rounds = vec![];
    for g in masks {
        let n = a.len() / 2;
        let (s0, s2, s3) = (0..n)
            .into_par_iter()
            .fold(
                || (E::ZERO, E::ZERO, E::ZERO),
                |(f, g, k), i| {
                    let da = a[i + n] - a[i];
                    let db = b[i + n] - b[i];
                    if cubic {
                        let d2 = db.square();
                        (
                            f + a[i] * (b[i] * (b[i] + nu.unwrap())),
                            g + a[i] * d2 + da * ((b[i].double() + nu.unwrap()) * db),
                            k + da * d2,
                        )
                    } else {
                        (f + a[i] * b[i], g + da * db, k)
                    }
                },
            )
            .reduce(
                || (E::ZERO, E::ZERO, E::ZERO),
                |(a, b, c), (x, y, z)| (a + x, b + y, c + z),
            );
        pending -= sum(&g);
        let z = F::new(n as u64);
        let mut msg = vec![s0 + (sofar + g[0] + pending.halve()) * z, s2 + g[2] * z];
        if cubic {
            msg.push(s3 + g[3] * z)
        }
        let (r, new) = next(ch, &msg, t);
        t = new;
        rounds.push(msg);
        path.push(r);
        sofar += poly(&g, r);
        rayon::join(|| fold(&mut a, r), || fold(&mut b, r));
    }
    let terminal = vec![a[0], b[0]];
    assert_eq!(t, final_value(&terminal, nu) + sofar);
    for &z in &terminal {
        send(ch, z)
    }
    (
        Transcript {
            total,
            rounds,
            terminal,
        },
        Trace { path, last: t },
    )
}
pub fn final_value(v: &[E], nu: Option<E>) -> E {
    v[0] * v[1] * nu.map_or(E::ONE, |x| v[1] + x)
}
pub fn replay(ch: &mut Ch, t: &Transcript, cubic: bool) -> Trace {
    let (d, n) = if cubic { (20, 3) } else { (QLOG, 2) };
    assert_eq!(t.rounds.len(), d);
    assert_eq!(t.terminal.len(), 2);
    send(ch, t.total);
    let mut last = t.total;
    let mut path = vec![];
    for m in &t.rounds {
        assert_eq!(m.len(), n);
        let (r, y) = next(ch, m, last);
        path.push(r);
        last = y;
    }
    for &z in &t.terminal {
        send(ch, z)
    }
    Trace { path, last }
}
