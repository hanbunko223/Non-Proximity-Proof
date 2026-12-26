//! Masked product sumcheck for the private range checks and KD geometry.
use super::*;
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
pub(super) fn run(
    ch: &mut Ch,
    w: &[F],
    mut a: Vec<E>,
    mut b: Vec<E>,
    l: E,
    off: usize,
) -> (Transcript, Trace) {
    assert_eq!(a.len(), b.len());
    assert!(a.len().is_power_of_two());
    let depth = a.len().ilog2() as usize;
    let nc = 3;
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
pub fn replay(ch: &mut Ch, t: &Transcript, d: usize) -> Trace {
    let n = 2;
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
