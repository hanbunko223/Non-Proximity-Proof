// For the GIST byte encoding, nonnegative coordinates imply
// ||x-q||² <= ||x||² + ||q||². Enrollment and verification check the
// two public limits independently. T is a genuine returned distance.
pub const GAP: u64 = if DIM == 960 { 1 << 22 } else { 2_575_624 };
pub fn admitted(x: &[u8]) -> bool {
    x.len() == DIM && (DIM == 128 || x.iter().map(|&z| (z as u64).pow(2)).sum::<u64>() <= 1 << 21)
}
pub fn check_bounds(ordered: &[u8]) {
    assert_eq!(ordered.len(), DIM * N);
    if DIM == 960 {
        assert!(ordered.par_chunks_exact(DIM).all(admitted));
        return;
    }
    let (l, h) = ordered
        .par_chunks(DIM)
        .map(|v| {
            let a = v.iter().map(|&x| (x as i64).pow(2)).sum::<i64>();
            let b = v.iter().map(|&x| x as i64).sum::<i64>();
            (a - 510 * b, a)
        })
        .reduce(|| (0, 0), |(l, h), (a, b)| (l.min(a), h.max(b)));
    assert!((h - l) as u64 <= GAP);
}
const _: () = assert!(1023 * GAP < (1u64 << 32) && GAP < SHIFT);
