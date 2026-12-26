//! Linear forms for masked checks. Evaluate contiguous columns symbolically
//! at WHIR verifier points, including columns starting at unaligned indices.
use super::*;
pub(super) fn mask(out: &mut [E], path: &[E], off: usize, initial: E, last: E) {
    let z = initial * F::new(1 << (path.len() - 1));
    for (j, &r) in path.iter().enumerate() {
        let mut t = last;
        for k in 0..3 {
            put(
                out,
                off + 9 * j + 3 * k,
                if k == 0 { z.double() } else { z } + t,
            );
            t *= r;
        }
    }
}
pub(super) fn put(out: &mut [E], i: usize, t: E) {
    for k in 0..3 {
        out[i - AUX + k] += t * base(k)
    }
}
// Sum chi_x(offset+i) * ratio^i * product chi_factor(i) for i<n.
// Low-to-high digit DP carries the offset and borrows for i-n.
pub(super) fn segment(x: &[E], offset: usize, n: usize, factors: &[&[E]], mut ratio: E) -> E {
    let mut dp = [[E::ONE, E::ZERO], [E::ZERO, E::ZERO]];
    for (k, &z) in x.iter().rev().enumerate() {
        let mut next = [[E::ZERO; 2]; 2];
        let mut weights = [E::ONE, ratio];
        for &v in factors {
            let b = if k < v.len() {
                v[v.len() - 1 - k]
            } else {
                E::ZERO
            };
            weights[0] *= E::ONE - b;
            weights[1] *= b;
        }
        for c in 0..2 {
            for borrow in 0..2 {
                for b in 0..2 {
                    let a = b + c + ((offset >> k) & 1);
                    let br = usize::from(b < borrow + ((n >> k) & 1));
                    next[a >> 1][br] +=
                        dp[c][borrow] * weights[b] * if a & 1 == 1 { z } else { E::ONE - z };
                }
            }
        }
        dp = next;
        ratio = ratio.square();
    }
    dp[0][1]
}
pub(super) fn add(a: &mut [E], off: usize, v: &[E], scale: E) {
    a[off..off + v.len()]
        .par_iter_mut()
        .zip(v)
        .for_each(|(z, &b)| *z += scale * b)
}
pub(super) fn dot_segment(x: &[E], off: usize, v: &[E]) -> E {
    // The last six variables are Boolean in the terminal WHIR cube.
    let k = x
        .iter()
        .rev()
        .take_while(|&&r| r == E::ZERO || r == E::ONE)
        .count()
        .min(6);
    let step = 1 << k;
    let lane = x[x.len() - k..]
        .iter()
        .fold(0usize, |a, &b| 2 * a + usize::from(b == E::ONE));
    let start = (lane + step - off % step) % step;
    let split = x.len() - 12;
    let a = eq(&x[..split]);
    let b = eq(&x[split..x.len() - k]);
    (start..v.len())
        .step_by(step)
        .map(|i| {
            let j = off + i;
            v[i] * a[j >> 12] * b[(j & 4095) >> k]
        })
        .sum()
}
