use super::index::*;
use curve25519_dalek::{ristretto::RistrettoPoint, traits::Identity};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
pub fn generators() -> Vec<RistrettoPoint> {
    (0..WIDTH + 2)
        .into_par_iter()
        .map(|i| {
            let mut wide = [0; 64];
            for j in 0..2 {
                let mut h = Sha256::new();
                h.update([40 + j as u8]);
                h.update(DOMAIN);
                h.update((i as u64).to_le_bytes());
                wide[32 * j..][..32].copy_from_slice(&h.finalize())
            }
            RistrettoPoint::from_uniform_bytes(&wide)
        })
        .collect()
}
pub fn small_sum(v: &[u32], g: &[RistrettoPoint], bits: usize) -> RistrettoPoint {
    assert_eq!(v.len(), g.len());
    let width = if v.len() < 512 { 5 } else { 8 };
    let mut acc = RistrettoPoint::identity();
    for col in (0..bits.div_ceil(width)).rev() {
        if col != bits.div_ceil(width) - 1 {
            for _ in 0..width {
                acc += acc
            }
        }
        let mut buckets = vec![RistrettoPoint::identity(); 1 << width];
        for (&x, b) in v.iter().zip(g) {
            let i = (x as usize >> (col * width)) & ((1 << width) - 1);
            if i != 0 {
                buckets[i] += b
            }
        }
        let mut sum = RistrettoPoint::identity();
        for bucket in buckets.iter().skip(1).rev() {
            sum += bucket;
            acc += sum
        }
    }
    acc
}
