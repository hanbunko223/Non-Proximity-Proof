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
        run(ch, w, a, b, lhs, G_MASK)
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
            Q_MASK,
        )
    }
}
#[path = "../../whir_common/quadratic.rs"]
mod quadratic;
use quadratic::run;
pub use quadratic::{Trace, Transcript};
pub fn replay(ch: &mut Ch, t: &Transcript, geometry: bool) -> Trace {
    quadratic::replay(ch, t, if geometry { GLOG } else { QLOG })
}
