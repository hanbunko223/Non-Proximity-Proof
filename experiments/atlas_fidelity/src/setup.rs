// Standalone trusted generation of group elements. No trapdoor is serialized.
use super::*;
use halo2::{poly::kzg::commitment::ParamsKZG, SerdeFormat};
struct Fixed(Vec<Vec<P>>);
impl Fixed {
    fn new() -> Self {
        let mut base = G1::generator();
        let mut tbl = Vec::new();
        for _ in 0..26 {
            let mut p = vec![G1::identity(); 1024];
            for i in 1..1024 {
                p[i] = p[i - 1] + base;
            }
            let mut a = vec![P::default(); 1024];
            G1::batch_normalize(&p, &mut a);
            tbl.push(a);
            for _ in 0..10 {
                base = base.double()
            }
        }
        Self(tbl)
    }
    fn mul(&self, x: F) -> G1 {
        let b = x.to_repr();
        let mut p = G1::identity();
        let mut bits = 0;
        let mut acc = 0usize;
        let mut i = 0;
        for byte in b {
            acc |= (byte as usize) << bits;
            bits += 8;
            if bits >= 10 {
                p += self.0[i][acc & 1023];
                bits -= 10;
                acc >>= 10;
                i += 1;
            }
        }
        p + self.0[i][acc]
    }
    fn many(&self, x: &[F]) -> Vec<P> {
        let mut p = vec![P::default(); x.len()];
        p.par_chunks_mut(2048)
            .zip(x.par_chunks(2048))
            .for_each(|(out, sc)| {
                let q: Vec<_> = sc.iter().map(|x| self.mul(*x)).collect();
                G1::batch_normalize(&q, out);
            });
        p
    }
}
fn lag(s: F, n: usize) -> Vec<F> {
    let om = root(n);
    let z = (s.pow_vartime([n as u64]) - F::ONE) * fr(n).invert().unwrap();
    let mut w = F::ONE;
    let mut a: Vec<_> = (0..n)
        .map(|_| {
            let v = s - w;
            w *= om;
            v
        })
        .collect();
    a.iter_mut().batch_invert();
    w = F::ONE;
    for x in &mut a {
        *x *= z * w;
        w *= om
    }
    assert_eq!(a.iter().copied().sum::<F>(), F::ONE);
    a
}
fn create(name: &str) -> Result<BufWriter<File>> {
    Ok(BufWriter::with_capacity(
        1 << 20,
        File::create_new(path(name))?,
    ))
}
pub fn setup() -> Result<()> {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(WORK, fs::Permissions::from_mode(0o700))?;
    let start = Instant::now();
    let g = Graph::load()?;
    let fixed = Fixed::new();
    let s = F::random(OsRng);
    let si = s.invert().unwrap();
    assert_eq!(fixed.mul(s), G1::generator() * s);
    let p = |x: F| fixed.mul(x).to_affine();
    let q = |x: F| (G2::generator() * x).to_affine();
    let mut w = F::ONE;
    let pow: Vec<_> = (0..H)
        .map(|_| {
            let v = w;
            w *= s;
            v
        })
        .collect();
    let zh = w - F::ONE;
    let params = ParamsKZG::<Bn256>::setup(1, OsRng).from_parts(
        LOG_H,
        fixed.many(&pow),
        Some(fixed.many(&lag(s, H))),
        Q::generator(),
        q(s),
    );
    let mut par = create("params")?;
    params.write_custom(&mut par, SerdeFormat::RawBytes)?;
    par.flush()?;
    let mut vk = create("tables.vk")?;
    let mut masks = create("masks")?;
    for x in [w, w * s] {
        masks.write_all(p(x).to_bytes().as_ref())?;
    }
    for t in 0..3 {
        let clock = Instant::now();
        let n = SIZES[t];
        let d = WIDTH[t];
        let z = s.pow_vartime([n as u64]) - F::ONE;
        let iz = z.invert().unwrap();
        let u = s.pow_vartime([(SIZES[0] - n + 2) as u64]) - F::ONE;
        let a = lag(s, n);
        let inv = fr(n).invert().unwrap();
        let tc: Vec<F> = (0..n)
            .into_par_iter()
            .fold(
                || (vec![F::ZERO; d], vec![0u32; d]),
                |(mut sums, mut v), i| {
                    g.fill(t, i, &mut v);
                    for (sum, x) in sums.iter_mut().zip(&v) {
                        *sum += a[i] * F::from(*x as u64);
                    }
                    (sums, v)
                },
            )
            .map(|(x, _)| x)
            .reduce(
                || vec![F::ZERO; d],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b) {
                        *x += y;
                    }
                    a
                },
            );
        for x in [u, z * u, z * u * zh.invert().unwrap()] {
            vk.write_all(q(x).to_bytes().as_ref())?;
        }
        for x in [u, z] {
            masks.write_all(p(x).to_bytes().as_ref())?;
        }
        for x in &tc {
            let rho = F::random(OsRng);
            let h = *x + rho * z;
            vk.write_all(p(h).to_bytes().as_ref())?;
            vk.write_all(q(h * u).to_bytes().as_ref())?;
            masks.write_all(&rho.to_repr())?;
        }
        vk.flush()?;
        masks.flush()?;
        let mut file = create(&format!("table{t}.cache"))?;
        // Appendix A. Separate L_j, R_j and X^mu R_j, then every cached quotient.
        for start_i in (0..n).step_by(4096) {
            let mut scalars = vec![F::ZERO; 4096 * (d + 3)];
            scalars.par_chunks_mut(d + 3).enumerate().for_each_init(
                || vec![0u32; d],
                |vals, (r, row)| {
                    let i = start_i + r;
                    g.fill(t, i, vals);
                    row[0] = a[i];
                    row[1] = (a[i] - inv) * si;
                    row[2] = row[1] * (u + F::ONE);
                    for ((out, c), x) in row[3..].iter_mut().zip(&tc).zip(vals) {
                        *out = (*c - F::from(*x as u64)) * (a[i] * iz);
                    }
                },
            );
            let points = fixed.many(&scalars);
            assert_eq!(points[3], (G1::generator() * scalars[3]).to_affine());
            for pt in points {
                file.write_all(pt.to_bytes().as_ref())?;
            }
            if start_i == 0 || (start_i + 4096) % 65536 == 0 {
                println!(
                    "{}",
                    json!({"table":t,"rows":start_i+4096,"table_sec":clock.elapsed().as_secs_f64(),"elapsed":start.elapsed().as_secs_f64()})
                );
            }
        }
        file.flush()?;
        file.get_ref().sync_all()?;
    }
    fs::write(path("ready"), b"atlas-v2-R-shift-32\n")?;
    Ok(())
}
