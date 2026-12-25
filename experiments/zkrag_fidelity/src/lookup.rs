// LogUp, HybridLookup and their masked sums (paper §§4.1, I.3).
use super::*;
use crate::pcs::*;
use std::os::unix::fs::FileExt;
fn mix(v: &[F], alpha: F) -> F {
    v.iter().rev().fold(F::ZERO, |s, &x| s * alpha + x)
}
fn vecmsm(a: &[F], b: &[P]) -> G1 {
    assert_eq!(a.len(), b.len());
    ms(a, b)
}
impl Session<'_> {
    // The same short random vector is embedded on both sides. Tensor dimensions
    // are ordered with its two axes last. The other axes use a zero selector.
    fn mask_sum(&mut self, v: V, mask: V, s: F) {
        self.sum("masked reciprocal sum", s, 1, &[v, mask], |x| x[0] + x[1]);
    }
    fn reciprocal(&mut self, v: &[V], alpha: F, pole: F, m: V) -> V {
        let n = self.size(m);
        let mut b = vec![];
        if self.pr {
            b = (0..n)
                .map(|i| {
                    v.iter()
                        .rev()
                        .fold(F::ZERO, |x, &j| alpha * x + self.a(j, i))
                        + pole
                })
                .collect();
            b.iter_mut().batch_invert();
            for (i, t) in b.iter_mut().enumerate() {
                *t *= self.a(m, i);
            }
        }
        let y = self.commit(n, b);
        let mut vs = v.to_vec();
        vs.extend([y, m]);
        self.zero("inverse", 2, &vs, |x| {
            (mix(&x[..v.len()], alpha) + pole) * x[v.len()] - x[v.len() + 1]
        });
        y
    }
    pub fn lookup(
        &mut self,
        tab: &[V],
        qry: &[V],
        n: usize,
        m: usize,
        perm: bool,
        idx: impl Fn(&Self, usize) -> usize,
    ) {
        self.logups += 1;
        assert_eq!(tab.len(), qry.len());
        let mult = if perm {
            assert_eq!(n, m);
            self.one(n)
        } else {
            let mut hist = vec![];
            if self.pr {
                hist = vec![F::ZERO; n];
                for j in 0..m {
                    hist[idx(self, j)] += F::ONE;
                }
            }
            let h = self.commit(n, hist);
            if n < self.size(h) {
                let active = self.one(n);
                self.zero("padded counts", 2, &[h, active], |x| x[0] * (F::ONE - x[1]));
            }
            h
        };
        let alpha = self.coin();
        let pole = self.coin();
        let a = self.reciprocal(tab, alpha, pole, mult);
        let ones = self.one(m);
        let b = self.reciprocal(qry, alpha, pole, ones);
        let pad = self.randvec(3);
        let mask = self.hint(4, |_, i| if i < 3 { pad[i] } else { F::ZERO });
        let raw = pad.iter().sum::<F>();
        let sa = self.field(raw + self.cols[a].a.iter().sum::<F>());
        let sb = self.field(raw + self.cols[b].a.iter().sum::<F>());
        assert_eq!(sa, sb, "LogUp mismatch at #{}", self.logups);
        self.mask_sum(a, mask, sa);
        self.mask_sum(b, mask, sb);
    }
    pub fn range(&mut self, v: V, width: usize) {
        let n = self.size(v);
        let mut digits = vec![];
        for off in (0..width).step_by(12) {
            let lim = 1 << 12.min(width - off);
            let d = if width <= 12 {
                v
            } else {
                self.hint(n, |s, i| f((s.num(v, i) >> off) & (lim - 1)))
            };
            let t = self.seq(lim);
            self.lookup(&[t], &[d], lim, n, false, |s, i| s.num(d, i));
            digits.push(d)
        }
        if width > 12 {
            digits.push(v);
            self.zero("digit reconstruction", 1, &digits, |x| {
                mix(&x[..x.len() - 1], f(4096)) - x[x.len() - 1]
            });
        }
    }
    pub fn bound(&mut self, n: usize, width: usize, deg: usize, vs: &[V], fun: impl Fn(&[F]) -> F) {
        let a = self.derive(n, "bounded difference", deg, vs, fun);
        self.range(a, width)
    }
    // Binding the four short-mask entries in Lagrange and PST encodings via
    // a common-response representation argument. Includes the last-variable
    // vanishing mask on the PST side. The two commitments precede the challenge.
    fn bridge(&mut self, pad: &[F], delta: F, cu: P, v: V) {
        let mut coeff = pad.to_vec();
        coeff.push(delta);
        coeff.push(self.cols[v].blind);
        let mut diff = Vec::new();
        let mut acc = F::ZERO;
        for j in 0..MASK {
            acc += self.cols[v].mask[1 + j];
            coeff.push(acc);
            diff.push(
                (self.key.power[MAX - 1][1 + j] - self.key.power[MAX - 1][2 + j]).to_affine(),
            );
        }
        let repr = |k: &Keys, x: &[F]| {
            // PST bases for four rows are public group elements in the proof key.

            (
                ms(&x[..4], &k.lag) + k.z * x[4],
                ms(&x[..4], &k.small) + k.h * x[5] + ms(&x[6..], &diff),
            )
        };
        let w = self.randvec(coeff.len());
        let (a, b) = repr(self.key, &w);
        let pa = self.pt(a);
        let pb = self.pt(b);
        let c = self.coin();
        let z: Vec<_> = w
            .iter()
            .zip(&coeff)
            .map(|(&a, &b)| self.field(a + c * b))
            .collect();
        if !self.pr {
            let (a, b) = repr(self.key, &z);
            assert_eq!(a, pa + cu * c);
            assert_eq!(b, pb + self.cols[v].comm.unwrap() * c);
        }
    }
    pub fn hybrid(&mut self, t: usize, cols: &[V], rows: &[usize], count: usize) {
        self.hybrid_count += 1;
        let begin = Instant::now();
        let k = self.key;
        let d = WIDTH[t];
        assert_eq!(cols.len(), d);
        let start = START[t] - 2;
        let mut points: Vec<Vec<P>> = vec![];
        if self.pr {
            assert_eq!(rows.len(), count);
            let sk = k.sk.as_ref().unwrap();
            points = rows
                .par_iter()
                .map(|&ix| {
                    assert!(ix < N);
                    let mut buf = vec![0u8; 64 * STRIDE];
                    sk.file
                        .read_exact_at(&mut buf, (ix * 64 * STRIDE) as u64)
                        .unwrap();
                    let mut p = vec![
                        P::from_raw_bytes_unchecked(&buf[..64]),
                        P::from_raw_bytes_unchecked(&buf[64..128]),
                    ];
                    for j in START[t]..START[t] + d {
                        p.push(P::from_raw_bytes_unchecked(&buf[64 * j..64 * j + 64]));
                    }
                    p
                })
                .collect();
        }
        let rm = self.random();
        let rs = self.random();
        let ds = self.random();
        let mult = self.pt(points.iter().fold(G1::identity(), |s, x| s + x[0]) + k.z * rm);
        let cs = self.pt(k.x * rs + k.z * ds);
        let alpha = self.coin();
        let ac = powers(alpha, d);
        let pole = self.coin();
        let one = self.one(count);
        let b = self.reciprocal(cols, alpha, pole, one);
        let raw = self.cols[b].a.iter().sum::<F>();
        let pad = self.randvec(4);
        let mask = self.hint(4, |_, i| pad[i]);
        let delta = self.random();
        let cu = self.pt(ms(&pad, &k.lag) + k.z * delta);
        self.bridge(&pad, delta, cu, mask);
        let h = self.field(raw + pad.iter().sum::<F>());
        let h2 = self.field(raw + pad.iter().sum::<F>());
        assert_eq!(h, h2);
        let ra = self.random();
        let mut a = G1::identity();
        let mut qa = G1::identity();
        let mut rc = G1::identity();
        if self.pr {
            let sk = k.sk.as_ref().unwrap();
            let vals = &self.cols[b].a[..count];
            let l: Vec<_> = points.iter().map(|p| p[0]).collect();
            let r: Vec<_> = points.iter().map(|p| p[1]).collect();
            let a0 = ms(vals, &l);
            a = a0 + k.z * ra;
            // Every column has its own cached quotient, including the node ID.
            let pieces: Vec<_> = (0..d)
                .into_par_iter()
                .map(|j| {
                    let bases: Vec<_> = points.iter().map(|p| p[j + 2]).collect();
                    vecmsm(vals, &bases).to_affine()
                })
                .collect();
            let rt = mix(&sk.masks[start..start + d], alpha);
            qa = ms(&ac, &pieces)
                + a0 * rt
                + ms(&ac, &k.t1[start..start + d]) * ra
                + gm(pole * ra - rm);
            let mut buf = vec![0; STRIDE * 64 * 4];
            sk.file.read_exact_at(&mut buf, 0).unwrap();
            let first: Vec<_> = buf
                .chunks_exact(STRIDE * 64)
                .map(|x| P::from_raw_bytes_unchecked(&x[64..128]))
                .collect();
            rc = ms(vals, &r) + ms(&pad, &first);
        }
        let a = self.pt(a);
        let eta = self.coin().square();
        let rc = self.pt(rc + k.u1 * (eta * rs));
        let qa = self.pt(qa);
        let qc = self.pt(gm(ra + delta + eta * ds));
        let zeta = self.coin();
        if !self.pr {
            let tab = msm_best(&ac, &k.t2[start..start + d]).to_affine();
            // A(T+pole)-M = QA Z; A+mask+eta S-H/N-X RC = QC Z.
            verify_pair(&[
                (a.into(), tab),
                (
                    a * (pole + zeta) - mult
                        + (cu + cs * eta - gm(h * f(N).invert().unwrap())) * zeta,
                    k.u,
                ),
                (-G1::from(qa) - qc * zeta, k.zu),
                (rc * (-zeta), k.tau),
            ]);
        }
        self.mask_sum(b, mask, h2);
        self.elapsed(["hybrid_embedding_s", "hybrid_graph_s"][t], begin)
    }
}
