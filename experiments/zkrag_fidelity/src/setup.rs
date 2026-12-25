// The generator has privileged access to the setup scalars only offline.
// The fixed-base multiplication routine is shared with the Atlas experiment.
use super::*;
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
    let om = F::ROOT_OF_UNITY.pow_vartime([1u64 << (F::S - n.trailing_zeros())]);
    let z = (s.pow_vartime([n as u64]) - F::ONE) * f(n).invert().unwrap();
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
fn newfile(p: &str) -> BufWriter<File> {
    BufWriter::with_capacity(1 << 20, File::create_new(p).unwrap())
}
pub fn generate() {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions("work", fs::Permissions::from_mode(0o700)).unwrap();
    let time = Instant::now();
    let g = Graph::load();
    let fixed = Fixed::new();
    let rand = || F::random(OsRng);
    let p = |x: F| fixed.mul(x).to_affine();
    let q = |x: F| (G2::generator() * x).to_affine();
    let mut vk = newfile("evidence/setup.vk");
    let mut lagfile = newfile("work/pst");
    let mut sec = newfile("work/masks");
    let mut cache = newfile("work/basis");
    for u in [g.entry, g.height, g.rows] {
        vk.write_all(&(u as u32).to_le_bytes()).unwrap();
    }
    let h = rand();
    vk.write_all(&p(h).to_bytes().as_ref()).unwrap();
    let r: Vec<F> = (0..MAX).map(|_| rand()).collect();
    for &x in &r {
        vk.write_all(&q(x).to_bytes().as_ref()).unwrap();
        for t in fixed.many(&powers(x, DEG + 1)) {
            vk.write_all(&t.to_bytes().as_ref()).unwrap()
        }
    }
    for n in 0..=MAX {
        let a = eqv(&r[MAX - n..]);
        for pt in fixed.many(&a) {
            pt.write_raw(&mut lagfile).unwrap()
        }
    }
    lagfile.flush().unwrap();
    fs::write("evidence/short.vk", &fsbytes("work/pst")[192..448]).unwrap();
    let s = rand();
    let z = s.pow_vartime([N as u64]) - F::ONE;
    let iz = z.invert().unwrap();
    let a = lag(s, N);
    let si = s.invert().unwrap();
    let ni = f(N).invert().unwrap();
    let u = s.square() - F::ONE;
    for x in [s, u, z * u] {
        vk.write_all(&q(x).to_bytes().as_ref()).unwrap();
    }
    for x in [s, u, z] {
        vk.write_all(&p(x).to_bytes().as_ref()).unwrap();
    }
    for &v in &a[..4] {
        vk.write_all(&p(v).to_bytes().as_ref()).unwrap();
    }
    let tc: Vec<_> = (0..STRIDE - 2)
        .into_par_iter()
        .map(|j| {
            a.iter()
                .enumerate()
                .map(|(i, t)| *t * f(g.col(i, j)))
                .sum::<F>()
        })
        .collect();
    for &t in &tc {
        let rho = rand();
        let c = t + rho * z;
        sec.write_all(&rho.to_repr()).unwrap();
        vk.write_all(&p(c).to_bytes().as_ref()).unwrap();
        vk.write_all(&q(c * u).to_bytes().as_ref()).unwrap()
    }
    vk.flush().unwrap();
    sec.flush().unwrap();
    for start in (0..N).step_by(2048) {
        let mut sc = vec![F::ZERO; 2048 * STRIDE];
        sc.par_chunks_mut(STRIDE).enumerate().for_each(|(b, row)| {
            let i = start + b;
            row[0] = a[i];
            row[1] = u * (a[i] - ni) * si;
            for (j, x) in row[2..].iter_mut().enumerate() {
                *x = (tc[j] - f(g.col(i, j))) * (a[i] * iz);
            }
        });
        let points = fixed.many(&sc);
        assert_eq!(points[17], gm(sc[17]).to_affine());
        for pt in points {
            pt.write_raw(&mut cache).unwrap()
        }
        if (start + 2048) % 32768 == 0 {
            println!(
                "{}",
                json!({"rows":start+2048,"sec":time.elapsed().as_secs_f64()})
            )
        }
    }
    cache.flush().unwrap();
    cache.get_ref().sync_all().unwrap();
    let digest = hash(&fsbytes("evidence/setup.vk"));
    fs::write("work/ready", &digest).unwrap();
    println!(
        "{}",
        json!({"setup_s":time.elapsed().as_secs_f64(),"vk_sha256":digest,"cache_bytes":STRIDE*N*64,"threads":rayon::current_num_threads()})
    )
}
