pub const GAP: u64 = 2_575_624;
pub fn check_bounds(ordered: &[u8]) {
    assert_eq!(ordered.len(), 128 * N);
    let (l, h) = ordered
        .par_chunks(128)
        .map(|v| {
            let a = v.iter().map(|&x| (x as i64).pow(2)).sum::<i64>();
            let b = v.iter().map(|&x| x as i64).sum::<i64>();
            (a - 510 * b, a)
        })
        .reduce(|| (0, 0), |(l, h), (a, b)| (l.min(a), h.max(b)));
    assert!((h - l) as u64 <= GAP);
}
