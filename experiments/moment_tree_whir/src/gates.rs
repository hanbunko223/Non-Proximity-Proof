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
        use index::POINT;
        let mut a = E::zero_vec(2 * POINT);
        let mut b = E::zero_vec(2 * POINT);
        b[..SITES].par_iter_mut().zip(gaps).for_each(|(x, &d)| {
            *x = E::from(if d < 0 {
                -F::new(d.unsigned_abs())
            } else {
                F::new(d as u64)
            });
        });
        let mut start = 0;
        let mut t = E::ONE;
        let mut l = E::ZERO;
        let u = usum();
        for j in 0..K {
            let m = w[j].as_canonical_u64() as usize;
            let n = w[LEN + j].as_canonical_u64() as usize;
            let p = if w[BOX + j] == F::ONE {
                start + m / 2
            } else {
                POINT + start
            };
            a[p..p + n].fill(t);
            l += t * (self.nu * u.eval(w, j) + w[V + j]);
            start += m;
            t *= self.r;
        }
        assert_eq!(start, N);
        a[SITES] = read_e(&w[AUX..]);
        b[SITES + 1] = read_e(&w[AUX + 3..]);
        run(ch, w, a, b, l, Some(self.nu))
    }
}
// Each wire is an affine form in the columns of a single slot. This is also
// the input to the verifier's compilation of the final WHIR linear relation.
#[derive(Clone, Debug, Default)]
pub struct Form {
    pub c: E,
    pub terms: Vec<(usize, E)>,
}
impl Form {
    pub fn constant(c: E) -> Self {
        Self { c, terms: vec![] }
    }
    pub fn col(id: usize) -> Self {
        Self::default().add(id, E::ONE)
    }
    pub fn add(mut self, id: usize, w: E) -> Self {
        self.terms.push((id, w));
        self
    }
    pub fn bias(mut self, t: E) -> Self {
        self.c += t;
        self
    }
    pub fn ext(mut self, id: usize, w: E) -> Self {
        for k in 0..3 {
            self.terms.push((id + k * K, w * base(k)));
        }
        self
    }
    pub fn eval(&self, w: &[F], j: usize) -> E {
        let mut v = self.c;
        for &(off, c) in &self.terms {
            v += c * w[off + j];
        }
        v
    }
}
fn digits4(start: usize, s: E) -> Form {
    let mut a = Form::default();
    for i in 0..4 {
        a = a.add((start + i) * K, s * F::new(1 << (12 * i)));
    }
    a
}
pub fn usum() -> Form {
    Form::col(K)
        .add(2 * K, E::from(F::new(1 << 11)))
        .add(3 * K, E::from(F::new(1 << 22)))
        .add(EX, -E::from(F::new(SHIFT)))
}
pub fn denom(lk: &Lookup, i: usize) -> Form {
    let f = Form::constant(lk.pole[typ(i)]);
    let s = (i / 2) * STRIDE;
    if i >= 4 {
        f.add((i - 4) * K, -E::ONE)
    } else if i % 2 == 0 {
        f.add(HI + s, -E::ONE)
            .ext(LT + s, -lk.alpha)
            .ext(EQ + s, -lk.alpha.square())
    } else {
        f.add(LO + s, -E::ONE)
            .ext(LL + s, -lk.alpha)
            .add(TILE + (i / 2) * K, -lk.alpha.square())
    }
}
pub struct Gate {
    pub a: Form,
    pub b: Form,
    pub c: Form,
    pub mul: E,
    pub mode: Mode,
}
#[derive(Clone, Copy, Debug)]
pub enum Mode {
    Local,
    Count,
    Virtual,
}
pub struct Quad {
    pub t: E,
    pub exc: E,
    pub dy: E,
}
impl Quad {
    pub fn draw(ch: &mut Ch) -> Self {
        Self {
            t: sample(ch),
            exc: sample(ch),
            dy: sample(ch),
        }
    }
    pub fn program(&self, lk: &Lookup, x: E) -> Vec<Gate> {
        let one = E::ONE;
        let v = Form::col;
        let nil = Form::default;
        let mut gates = Vec::new();
        let mut scale = one;
        let step = self.t.exp_u64(K as u64);
        let mut gate = |a, b, c| {
            gates.push(Gate {
                a,
                b,
                c,
                mul: scale,
                mode: Mode::Local,
            });
            scale *= step;
        };
        for i in [EX, BOX] {
            gate(v(i), v(i).bias(-one), nil());
        }
        gate(v(EX), v(BOX), nil());
        // n = m + box*(1-m). A box replaces m rows by one gap.
        gate(v(BOX), v(0).bias(-one), v(0).add(LEN, -one));
        gate(v(BOX), v(TILE).add(0, -one), nil());
        // Force strictly closer exceptions to be point singletons.
        gate(v(EX), v(0).bias(-one), nil());
        // u^2 - (n-1)*(v+delta) = slack. Two independently bound products
        // use one shared random scale for their sum.

        gate(usum(), usum(), digits4(4, one));
        gate(v(LEN).bias(-one), digits4(8, -one).add(V, -one), nil());
        for s in 0..2 {
            gate(
                nil().ext(EQ + s * STRIDE, one),
                nil().ext(LL + s * STRIDE, one),
                nil().ext(PA + s * 3 * K, one).ext(LT + s * STRIDE, -one),
            );
        }
        for c in 0..SLOTS {
            gate(
                nil().ext(INV + 3 * c * K, one),
                denom(lk, c),
                Form::constant(one),
            );
        }
        gates[7].mul = gates[6].mul;
        gates.push(Gate {
            a: v(EX),
            b: v(0),
            c: nil(),
            mul: self.exc,
            mode: Mode::Count,
        });
        gates.push(Gate {
            a: nil().ext(PB, one).ext(PA, -one),
            b: Form::constant(x).add(BOX, one - x.double()),
            c: nil(),
            mul: self.dy,
            mode: Mode::Virtual,
        });
        assert!(gates.len() * K < QSIZE - 2);
        gates
    }
    pub fn prove(
        &self,
        ch: &mut Ch,
        w: &[F],
        h: usize,
        lk: &Lookup,
        r: E,
        y: E,
        x: &[E],
    ) -> (Transcript, Trace) {
        let mut a = E::zero_vec(QSIZE);
        let mut b = E::zero_vec(QSIZE);
        let g = self.program(lk, x[0]);
        let t = powers(self.t, K);
        let rho = powers(r, K);
        let mut lhs =
            self.exc * F::new(h as u64) + self.dy * (y - at(x, SITES) * read_e(&w[AUX..]));
        lhs += a
            .par_chunks_mut(K)
            .zip(b.par_chunks_mut(K))
            .zip(g.par_iter())
            .map(|((aa, bb), gate)| {
                let mut z = E::ZERO;
                for j in 0..K {
                    let s = gate.mul
                        * match gate.mode {
                            Mode::Count => E::ONE,
                            Mode::Local => t[j],
                            Mode::Virtual => rho[j],
                        };
                    aa[j] = gate.a.eval(w, j);
                    bb[j] = s * gate.b.eval(w, j);
                    z += s * gate.c.eval(w, j);
                }
                z
            })
            .sum::<E>();
        a[QSIZE - 2] = read_e(&w[Q_PAD..]);
        b[QSIZE - 1] = read_e(&w[Q_PAD + 3..]);
        run(ch, w, a, b, lhs, None)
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
    nu: Option<E>,
) -> (Transcript, Trace) {
    let cubic = nu.is_some();
    let (depth, off, nc) = if cubic {
        (21, C_MASK, 4)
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
    let (d, n) = if cubic { (21, 3) } else { (QLOG, 2) };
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

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interval_relation_rejects_inconsistent_data() {
        let x = (1..=21)
            .map(|k| E::from(F::new(121 + k)))
            .collect::<Vec<_>>();
        let table = Table::new(&x);
        let lk = Lookup {
            alpha: E::from(F::new(44)),
            pole: [E::from(F::new(37)); 5],
        };
        let mut w = F::zero_vec(SIZE);
        // Box covering [0,4), followed by point intervals of at most 1023.
        w[0] = F::new(4);
        w[BOX] = F::ONE;
        w[LEN] = F::ONE;
        let mut left = N - 4;
        for i in 1..K {
            let m = left.min(1023);
            w[i] = F::new(m as u64);
            w[LEN + i] = w[i];
            left -= m;
        }
        table.fill(&mut w);
        let q = Quad {
            t: E::from(F::new(11)),
            exc: E::ONE,
            dy: E::ONE,
        };
        let gs = q.program(&lk, x[0]);
        let check = |r: &[F]| {
            let mut s = E::ZERO;
            for g in &gs[..10] {
                s += g.mul * (g.a.eval(r, 0) * g.b.eval(r, 0) - g.c.eval(r, 0));
            }
            s == E::ZERO
        };
        assert!(check(&w));
        for at in [EX, BOX, LEN, 0, K, TILE, PA, PB, 4 * K] {
            let old = w[at];
            w[at] += F::ONE;
            assert!(!check(&w), "bad column {at}");
            w[at] = old;
        }
        // A real two-row moment [1,2] has slack 4. Larger fake variance cannot pass.
        w[BOX] = F::ZERO;
        w[0] = F::TWO;
        w[LEN] = F::TWO;
        w[K] = F::new(3);
        w[V] = F::new(5);
        w[4 * K] = F::new(4);
        assert!(check(&w));
        w[8 * K] = F::TWO;
        assert!(!check(&w));
    }
}
