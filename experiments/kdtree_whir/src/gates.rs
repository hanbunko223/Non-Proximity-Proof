//! Both layers use a quadratic masked sumcheck. Neither sends unmasked
//! terminal evaluations, including the projection of the record gaps.
use super::*;
use layout::*;
pub struct Geometry {
    pub point: Vec<E>,
}
impl Geometry {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            point: (0..GLOG).map(|_| sample(ch)).collect(),
        }
    }
    pub fn prove(&self, ch: &mut Ch, w: &[F], gaps: &[i64]) -> (Transcript, Trace) {
        let mut a = eq(&self.point);
        a[SITES..].fill(E::ZERO);
        let mut b = E::zero_vec(GRID);
        let lhs = a[..SITES]
            .par_iter_mut()
            .zip(&mut b[..SITES])
            .enumerate()
            .map(|(i, (x, y))| {
                let z = *x
                    * (w[LOW + i] + w[HIGH + i] * F::new(RADIX as u64) - w[EX + i] * F::new(SHIFT));
                *x *= w[i];
                let g = gaps[i];
                *y = E::from(if g < 0 {
                    -F::new(g.unsigned_abs())
                } else {
                    F::new(g as u64)
                });
                z
            })
            .sum();
        a[GRID - 2] = read_e(&w[G_PAD..]);
        b[GRID - 1] = read_e(&w[G_PAD + 3..]);
        run(ch, w, a, b, lhs, true)
    }
}
pub struct Quad {
    pub weights: [E; 4],
    pub point: Vec<E>,
}
impl Quad {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            weights: std::array::from_fn(|_| sample(ch)),
            point: (0..GLOG).map(|_| sample(ch)).collect(),
        }
    }
    pub fn prove(&self, ch: &mut Ch, w: &[F], lk: &Lookup) -> (Transcript, Trace) {
        let mut a = E::zero_vec(QSIZE);
        let mut b = E::zero_vec(QSIZE);
        let t = eq(&self.point);
        let sums = t[..SITES].par_iter().copied().sum::<E>();
        a.par_chunks_mut(8192)
            .zip(b.par_chunks_mut(8192))
            .enumerate()
            .for_each(|(block, (aa, bb))| {
                let j = block * 8192 / GRID;
                let start = block * 8192 % GRID;
                if start >= SITES {
                    return;
                }
                let n = aa.len().min(SITES - start);
                let coef = self.weights[j];
                for k in 0..n {
                    let i = start + k;
                    let scale = coef * t[i];
                    if j < 2 {
                        let v = w[j * SITES + i];
                        aa[k] = E::from(v);
                        bb[k] = scale * (v - F::ONE);
                    } else {
                        aa[k] = ext(w, INV + (j - 2) * 3 * SITES, i);
                        bb[k] = scale * (lk.pole - w[j * SITES + i]);
                    }
                }
            });
        a[QSIZE - 2] = read_e(&w[Q_PAD..]);
        b[QSIZE - 1] = read_e(&w[Q_PAD + 3..]);
        run(
            ch,
            w,
            a,
            b,
            (self.weights[2] + self.weights[3]) * sums,
            false,
        )
    }
}
#[derive(Serialize, Deserialize, Clone)]
pub struct Transcript {
    pub total: E,
    pub rounds: Vec<Vec<E>>,
    pub terminal: Vec<E>,
}
fn poly(g: &[E], x: E) -> E {
    g.iter().rev().fold(E::ZERO, |a, &b| a * x + b)
}
fn sum(g: &[E]) -> E {
    g[0] + g.iter().copied().sum::<E>()
}
fn mask(w: &[F], start: usize, n: usize) -> Vec<E> {
    (0..n).map(|i| read_e(&w[start + 3 * i..])).collect()
}
fn next(ch: &mut Ch, m: &[E], s: E) -> (E, E) {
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
    geometry: bool,
) -> (Transcript, Trace) {
    let (depth, off, nc) = if geometry {
        (GLOG, G_MASK, 3)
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
        let (s0, s2) = (0..n)
            .into_par_iter()
            .fold(
                || (E::ZERO, E::ZERO),
                |(f, g), i| (f + a[i] * b[i], g + (a[i + n] - a[i]) * (b[i + n] - b[i])),
            )
            .reduce(|| (E::ZERO, E::ZERO), |(f, g), (x, y)| (f + x, g + y));
        pending -= sum(&g);
        let z = F::new(n as u64);
        let msg = vec![s0 + (sofar + g[0] + pending.halve()) * z, s2 + g[2] * z];

        let (r, new) = next(ch, &msg, t);
        t = new;
        rounds.push(msg);
        path.push(r);
        sofar += poly(&g, r);
        rayon::join(|| fold(&mut a, r), || fold(&mut b, r));
    }
    let terminal = vec![a[0], b[0]];
    assert_eq!(t, terminal[0] * terminal[1] + sofar);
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
pub fn replay(ch: &mut Ch, t: &Transcript, geometry: bool) -> Trace {
    let (d, n) = if geometry { (GLOG, 2) } else { (QLOG, 2) };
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
