//! Atlas Sect. 5.2. CQ authenticates the first WIDTH columns of each table
//! directly to the corresponding first-phase Halo2 commitments.
use super::{trace::*, *};
use halo2::{
    circuit::{Layouter, SimpleFloorPlanner, Value},
    plonk::{Error as ErrH, *},
    poly::Rotation,
};
type E = Expression<F>;
fn c(n: usize) -> E {
    E::Constant(fr(n))
}
fn bit(x: E) -> E {
    x.clone() * (x - c(1))
}
#[derive(Clone)]
pub struct Config {
    w: Vec<Column<Advice>>,
    f: Vec<Column<Fixed>>,
    theta: Challenge,
    beta: Challenge,
    z: [Column<Advice>; 2],
}
#[derive(Default, Clone, Copy)]
pub struct Search<'a>(pub Option<&'a Trace>);
impl Circuit<F> for Search<'_> {
    type Config = Config;
    type FloorPlanner = SimpleFloorPlanner;
    fn without_witnesses(&self) -> Self {
        Self(None)
    }
    fn configure(m: &mut ConstraintSystem<F>) -> Config {
        let w: Vec<_> = (0..ADVICE).map(|_| m.advice_column()).collect();
        let f: Vec<_> = (0..NR).map(|_| m.fixed_column()).collect();
        let input = m.instance_column();
        let theta = m.challenge_usable_after(FirstPhase);
        let beta = m.challenge_usable_after(FirstPhase);
        let z = [(); 2].map(|_| m.advice_column_in(SecondPhase));
        for j in (EDGE..QC).chain([0, LV, RAW, SID, SD, S0, MIN, NEXT_LV, CD, WORST]) {
            m.enable_equality(w[j]);
        }
        // halo2-axiom 0.5.3 caps its inferred degree at five by default.
        // The time-tagged lookup has degrees (3,2), requiring 2+3+2.
        m.set_minimum_degree(7);
        let a = |j: usize| w[j].cur::<F>();
        let q = |j: usize| f[j].cur::<F>();
        let r = |j: usize, t: i32| w[j].rot::<F>(t);
        let limbs = |j: usize| a(LIMBS + 2 * j) + c(DIGIT) * a(LIMBS + 2 * j + 1);
        m.create_gate("public statement and exact distances", |meta| {
            let mut v = vec![
                q(START) * (a(0) - c(ENTRY)),
                q(START) * (a(LV) - c(HEIGHT)),
                q(ANSWER) * (a(0) - a(CI)),
            ];
            let mut dist = c(0);
            for j in 0..D {
                let x = a(QC + j);
                v.push(q(START) * (x.clone() - meta.query_instance(input, Rotation(j as i32))));
                v.push(q(RUN) * (x.clone() - r(QC + j, 1)));
                let y = a(j + 1) - x;
                dist = dist + y.clone() * y;
            }
            for j in 0..=D {
                let off = (D + K * j) as i32 - (OUT + 1) as i32;
                v.push(q(ANSWER) * (a(j) - meta.query_instance(input, Rotation(off))));
            }
            v.extend([
                q(DIST) * a(0) * a(ZERO),
                q(DIST) * (a(0) * a(INVERSE) + a(ZERO) - c(1)),
                q(DIST) * a(0) * (a(RAW) - dist),
                q(DIST) * a(ZERO) * (a(RAW) - c(INF)),
            ]);
            v
        });
        // Time tags restrict a match to the neighborhood of that step.
        m.lookup_any("greedy membership", |_| {
            let s = q(GREEDY);
            let t = q(GN);
            vec![
                (s.clone() * q(TAG), t.clone() * q(TAG)),
                (s.clone() * r(0, G as i32), t.clone() * a(0)),
                (s.clone() * r(LV, G as i32), t.clone() * a(LV)),
            ]
        });
        m.create_gate("greedy minimum, rank order and boundary", |_| {
            vec![
                // Eq. (2). At the drop edge the extra unit is required
                // precisely when the selected node stays on this level.
                q(GN) * (a(RAW) - a(MIN) - q(DROP) * (a(NEXT_LV) - a(LV)) - limbs(0)),
                q(BEAM_INIT) * (a(CI) - r(0, -2)),
                q(BEAM_INIT) * (a(CD) - r(RAW, -2)),
                (q(BEAM_INIT) + q(INIT)) * a(CP),
                q(INIT) * a(CI),
                q(INIT) * (a(CD) - c(INF)),
                q(ASC) * (r(CD, 1) - a(CD) - limbs(1)),
                q(NB) * (a(WD) - a(WORST) - limbs(2)),
            ]
        });
        m.create_gate("unprocessed minimum", |_| {
            vec![
                q(BS) * a(SID) * a(S0),
                q(BS) * (a(SID) * a(SEL_INV) + a(S0) - c(1)),
                q(BS) * a(S0) * (a(SD) - c(INF)),
                q(CAN) * bit(a(CP)),
                q(CAN) * bit(a(SEL)),
                q(CAN) * a(SEL) * (a(CI) - a(SID)),
                q(CAN) * a(SEL) * a(CP),
                q(CAN) * a(SEL) * a(S0),
                q(CAN) * (a(TV) - (c(1) - a(CP)) * a(CI)),
                q(CAN) * (a(TD) - (c(1) - a(CP)) * a(CD) - a(CP) * c(INF)),
                q(CAN) * (a(TD) - a(SD) - limbs(0)),
            ]
        });
        m.lookup_any("time-tagged selection", |_| {
            let s = q(BS) * (c(1) - a(S0));
            let t = q(CAN);
            vec![
                (s.clone() * q(TAG), t.clone() * q(TAG)),
                (s.clone() * a(SID), t.clone() * a(TV)),
                (s.clone() * a(SD), t.clone() * a(TD)),
                (s, t * (a(CP) + a(SEL))),
            ]
        });
        m.create_gate("considered history and substitution", |_| {
            let ds = r(SORT_FLAG, 1) - a(SORT_FLAG);
            vec![
                q(NB) * bit(a(CONS)),
                q(NB) * a(ZERO) * (c(1) - a(CONS)),
                // Only ID zero can be kept as an infinite-distance candidate.
                // A real duplicate at infinity must leave through the discarded list.
                q(ALL_CAN) * a(CI) * (c(1) - (a(CD) - c(INF)) * a(PAD_INV)),
                q(NB) * (a(ND) - (c(1) - a(CONS)) * a(RAW) - a(CONS) * c(INF)),
                q(NB) * (a(CONS) - a(ZERO)) * (q(TAG) - a(PREV) - c(1) - a(LIMBS + 8)),
                (q(RUN) + q(LAST)) * (a(HIST_ID) - (q(NB) + q(SEED)) * a(0)),
                (q(RUN) + q(LAST)) * (a(FIRST) - q(SEED) - q(NB) * (c(1) - a(CONS))),
                q(RUN) * bit(ds),
                (q(RUN) + q(LAST)) * bit(a(SORT_FLAG)),
                q(RUN) * (c(1) - r(SORT_FLAG, 1)) * (r(SORT_ID, 1) - a(SORT_ID) - c(1) - limbs(3)),
            ]
        });
        m.lookup_any("seen in strictly earlier neighborhood", |_| {
            let s = q(NB) * (a(CONS) - a(ZERO));
            let t = q(NB) + q(SEED);
            vec![(s.clone() * a(0), t * a(0)), (s * a(PREV), q(NB) * q(TAG))]
        });
        for j in LIMBS..ADVICE {
            m.lookup_any(format!("range {j}"), |_| {
                vec![((q(RUN) + q(LAST)) * a(j), q(RANGE))]
            });
        }
        // Retained and discarded entries are one multiset, tagged by step.
        m.create_gate("tagged beam permutation and first occurrences", |_| {
            let b = beta.expr();
            let h = theta.expr();
            let tup = |id: E, dist: E, done: E| {
                b.clone() + q(TAG) + h.clone() * (id + h.clone() * (dist + h.clone() * done))
            };
            let left = tup(a(CI), a(CD), a(CP) + a(SEL));
            let right = tup(r(CI, B as i32), r(CD, B as i32), r(CP, B as i32));
            let add = tup(a(0), a(ND), c(0));
            let rest = tup(a(WI), a(WD), a(WP));
            let l = z[0].cur::<F>() * left;
            let p = z[0].next::<F>() * right;
            let l2 = z[1].cur::<F>() * (b.clone() + c(1) - a(FIRST) + h.clone() * a(HIST_ID));
            let p2 = z[1].next::<F>() * (b + a(SORT_FLAG) + h * a(SORT_ID));
            let mut v = vec![
                q(NB) * (l.clone() * add - p.clone() * rest),
                (q(CAN) - q(NB)) * (l - p),
                (q(RUN) + q(LAST) - q(CAN)) * (z[0].cur::<F>() - z[0].next::<F>()),
                (q(RUN) + q(LAST)) * (l2 - p2),
            ];
            for col in z {
                v.push(q(START) * (col.cur::<F>() - c(1)));
                v.push(q(LAST) * (col.next::<F>() - c(1)));
            }
            v
        });
        Config {
            w,
            f,
            theta,
            beta,
            z,
        }
    }
    fn synthesize(&self, cfg: Config, mut lay: impl Layouter<F>) -> std::result::Result<(), ErrH> {
        lay.assign_region(
            || "atlas",
            |mut reg| {
                for i in 0..LEN {
                    for (j, x) in flags(i).into_iter().enumerate() {
                        reg.assign_fixed(cfg.f[j], i, fr(x));
                    }
                }
                for (j, col) in cfg.w.iter().enumerate() {
                    for i in 0..LEN {
                        let v = self.0.map(|tr| tr.w[j][i]).unwrap_or(F::ZERO);
                        reg.assign_advice(*col, i, Value::known(v));
                    }
                }
                let cell = |j: usize, i: usize| halo2::circuit::Cell {
                    column: cfg.w[j].into(),
                    row_offset: i,
                };
                // Edge tuples are replicated across all positions of the neighborhood.
                for t in 0..TG {
                    let b = t * G;
                    for k in 0..G {
                        for j in 0..WIDTH[1] {
                            reg.constrain_equal(
                                cell(EDGE + j, b + k),
                                cell(if j % 2 == 0 { 0 } else { LV }, b + j / 2),
                            );
                        }
                        // The next node occupies the next selected row,
                        // including the terminal row before beam initialization.
                        reg.constrain_equal(cell(MIN, b + k), cell(RAW, b + G));
                        reg.constrain_equal(cell(NEXT_LV, b + k), cell(LV, b + G));
                    }
                }
                for t in 0..TB {
                    let b = BASE + B * t;
                    for k in 0..B {
                        for j in 0..WIDTH[2] {
                            reg.constrain_equal(
                                cell(BOT + j, b + k),
                                cell(if j == 0 { SID } else { 0 }, b + j),
                            );
                        }
                        if k > 0 {
                            for j in [SID, SD, S0] {
                                reg.constrain_equal(cell(j, b), cell(j, b + k));
                            }
                        }
                        if k > 0 && k <= 2 * M {
                            reg.constrain_equal(cell(WORST, b + k), cell(CD, b + B + EF));
                        }
                    }
                }
                reg.next_phase();
                let theta = reg.get_challenge(cfg.theta);
                let beta = reg.get_challenge(cfg.beta);
                for j in 0..2 {
                    let adv = theta.zip(beta).map(|(h, b)| {
                        self.0
                            .map(|tr| tr.product(j, h, b))
                            .unwrap_or_else(|| vec![F::ZERO; LEN + 1])
                    });
                    for (i, x) in adv.transpose_vec(LEN + 1).into_iter().enumerate() {
                        reg.assign_advice(cfg.z[j], i, x);
                    }
                }
                Ok(())
            },
        )
    }
}
impl Trace {
    fn product(&self, j: usize, h: F, b: F) -> Vec<F> {
        let w = &self.w;
        let mut num = vec![F::ONE; LEN];
        let mut den = num.clone();
        for i in 0..LEN {
            let a = |k: usize| w[k][i];
            if j == 1 {
                num[i] = b + F::ONE - a(FIRST) + h * a(HIST_ID);
                den[i] = b + a(SORT_FLAG) + h * a(SORT_ID);
            } else if flags(i)[CAN] != 0 {
                let tup = |id: F, d: F, p: F| b + fr(flags(i)[TAG]) + h * (id + h * (d + h * p));
                num[i] = tup(a(CI), a(CD), a(CP) + a(SEL));
                den[i] = tup(w[CI][i + B], w[CD][i + B], w[CP][i + B]);
                if flags(i)[NB] != 0 {
                    num[i] *= tup(a(0), a(ND), F::ZERO);
                    den[i] *= tup(a(WI), a(WD), a(WP));
                }
            }
        }
        den.iter_mut().batch_invert();
        let mut z = vec![F::ONE; LEN + 1];
        for i in 0..LEN {
            z[i + 1] = z[i] * num[i] * den[i];
        }
        z
    }
}
pub fn check(id: usize) -> Result<()> {
    let qs = data("queries")?;
    let q = &qs[id * D..id * D + D];
    let g = Graph::load()?;
    let a = g.search(q, true).1.unwrap();
    drop(g);
    let instance = public(q, &a.answers)?;
    let p = halo2::dev::MockProver::run(LOG_H, &Search(Some(&a)), vec![instance])?;
    if let Err(e) = p.verify() {
        for f in e.iter().take(4) {
            eprintln!("{f:?}");
        }
        anyhow::bail!("{} errors", e.len());
    }
    println!("constraints accepted");
    Ok(())
}
