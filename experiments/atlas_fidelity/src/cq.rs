//! Appendix A. Three selector-aware cq+ arguments bound to Halo2 advice.
use super::{halo::Par, trace::*, *};
use halo2::{
    arithmetic::{best_multiexp as msm, eval_polynomial},
    fft::{baseline, recursive::FFTData},
    halo2curves::{
        bn256::{multi_miller_loop, G2Prepared, Gt},
        ff::FromUniformBytes,
        pairing::MillerLoopResult,
    },
    poly::commitment::ParamsProver,
};
use std::{collections::BTreeMap, os::unix::fs::FileExt};
pub const BYTES: usize = 3 * 10 * 32;
#[derive(Default)]
pub struct Accounting {
    pub read_s: f64,
    pub decode_s: f64,
    pub points: usize,
    pub distinct_rows: usize,
    pub quotient_s: f64,
}
type Pair = (P, G2Prepared);
fn pair(terms: &[(G1, Q)]) -> bool {
    let terms: Vec<Pair> = terms
        .iter()
        .map(|(x, y)| (x.to_affine(), G2Prepared::from(*y)))
        .collect();
    multi_miller_loop(&terms.iter().map(|(x, y)| (x, y)).collect::<Vec<_>>()).final_exponentiation()
        == Gt::identity()
}
struct Fiat(blake2b_simd::State);
impl Fiat {
    fn new(dom: F, proof: &[u8], t: usize) -> Self {
        let mut s = blake2b_simd::Params::new().to_state();
        s.update(b"atlas-appendix-A-v1")
            .update(&dom.to_repr())
            .update(&[t as u8])
            .update(&(proof.len() as u64).to_le_bytes())
            .update(proof);
        Self(s)
    }
    fn add(&mut self, p: P) {
        self.0.update(p.to_bytes().as_ref());
    }
    fn scalar(&mut self, x: F) {
        self.0.update(&x.to_repr());
    }
    fn challenge(&mut self, name: &[u8]) -> F {
        self.0.update(name);
        let c = F::from_uniform_bytes(self.0.finalize().as_array());
        self.scalar(c);
        c
    }
}
fn fft(v: &mut [F], inv: bool) {
    let n = v.len();
    let w = root(n);
    let r = w.invert().unwrap();
    let aux = FFTData::new(n, w, r);
    baseline::fft(v, if inv { r } else { w }, n.trailing_zeros(), &aux, inv);
    if inv {
        let invn = fr(n).invert().unwrap();
        for x in v {
            *x *= invn;
        }
    }
}
fn powers(s: F, n: usize) -> Vec<F> {
    let mut x = F::ONE;
    (0..n)
        .map(|_| {
            let z = x;
            x *= s;
            z
        })
        .collect()
}
fn selector(t: usize) -> Vec<F> {
    (0..H).map(|i| fr(selected(t, i) as usize)).collect()
}
fn fold(points: &[P], v: &[F]) -> G1 {
    msm(v, points)
}
fn point(x: F) -> G1 {
    G1::generator() * x
}
fn fresh() -> F {
    F::random(OsRng)
}
pub struct Table {
    u: Q,
    zu: Q,
    shift: Q,
    t1: Vec<P>,
    t2: Vec<Q>,
    sel: P,
}
pub struct Secrets {
    u: P,
    z: P,
    mask: Vec<F>,
    file: File,
    extra: [P; 2],
}
impl Secrets {
    // Use standard compressed BN254 G1 storage for the entire table.
    // Count decoding separately from polynomial arithmetic and positional I/O.
    fn load(&self, i: usize, first: usize, len: usize, stats: &mut Accounting) -> Result<Vec<P>> {
        let width = self.mask.len() + 3;
        ensure!(first + len <= width);
        let clock = Instant::now();
        let mut bytes = vec![0u8; 32 * len];
        self.file
            .read_exact_at(&mut bytes, ((i * width + first) * 32) as u64)?;
        stats.read_s += clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let mut stream = bytes.as_slice();
        let res = (0..len)
            .map(|_| readp(&mut stream))
            .collect::<Result<Vec<_>>>()?;
        ensure!(stream.is_empty());
        stats.decode_s += clock.elapsed().as_secs_f64();
        stats.points += len;
        Ok(res)
    }
    fn commit(&self, par: &Par, v: &[F]) -> G1 {
        let n = H.min(v.len());
        let mut c = msm(&v[..n], &par.get_g()[..n]);
        for (i, x) in v[n..].iter().enumerate() {
            c += self.extra[i] * *x;
        }
        c
    }
}
pub fn tables(par: &Par) -> Result<Vec<Table>> {
    let mut bytes = BufReader::new(File::open(pubpath("tables.vk"))?);
    let mut a = Vec::new();
    for t in 0..3 {
        let u = readq(&mut bytes)?;
        let zu = readq(&mut bytes)?;
        let shift = readq(&mut bytes)?;
        let mut t1 = vec![];
        let mut t2 = vec![];
        for _ in 0..WIDTH[t] {
            t1.push(readp(&mut bytes)?);
            t2.push(readq(&mut bytes)?);
        }
        // Once per pinned index. Check consistency of the masked G1/G2 columns.
        let v = powers(fresh(), WIDTH[t]);
        ensure!(
            pair(&[
                (msm(&v, &t1), u),
                (-G1::generator(), msm(&v, &t2).to_affine())
            ]),
            "invalid table key"
        );
        let mut s = selector(t);
        fft(&mut s, true);
        a.push(Table {
            u,
            zu,
            shift,
            t1,
            t2,
            sel: msm(&s, par.get_g()).to_affine(),
        });
    }
    ensure!(bytes.bytes().next().is_none());
    Ok(a)
}
pub fn secrets() -> Result<Vec<Secrets>> {
    ensure!(fs::read(path("ready"))? == b"atlas-v2-R-shift-32\n");
    let mut a = Vec::new();
    let mut r = BufReader::new(File::open(path("masks"))?);
    let extra = [readp(&mut r)?, readp(&mut r)?];
    for t in 0..3 {
        let u = readp(&mut r)?;
        let z = readp(&mut r)?;
        let mask = (0..WIDTH[t])
            .map(|_| readf(&mut r))
            .collect::<Result<Vec<_>>>()?;
        let file = File::open(path(&format!("table{t}.cache")))?;
        ensure!(file.metadata()?.len() == (32 * SIZES[t] * (WIDTH[t] + 3)) as u64);
        a.push(Secrets {
            u,
            z,
            mask,
            file,
            extra,
        });
    }
    Ok(a)
}
fn divide_z(poly: &[F], domain: usize) -> Vec<F> {
    assert!(poly.len() > domain && domain > 0);
    let mut rest = poly.to_vec();
    let mut result = vec![F::ZERO; poly.len() - domain];
    for j in (domain..poly.len()).rev() {
        result[j - domain] = rest[j];
        let carry = rest[j];
        rest[j - domain] += carry;
    }
    result
}
fn quotient(b: &[F], f: &[F], gamma: F, sel: &[F]) -> Result<Vec<F>> {
    let mut p = b.to_vec();
    let mut q = f.to_vec();
    q[0] += gamma;
    p.resize(H * 4, F::ZERO);
    q.resize(H * 4, F::ZERO);
    fft(&mut p, false);
    fft(&mut q, false);
    for (x, y) in p.iter_mut().zip(q) {
        *x *= y;
    }
    fft(&mut p, true);
    for (x, y) in p.iter_mut().zip(sel) {
        *x -= y;
    }
    let mut quot = vec![F::ZERO; H + 1];
    for i in (H..=2 * H).rev() {
        quot[i - H] = p[i];
        let v = p[i];
        p[i - H] += v;
    }
    ensure!(p[..H].iter().all(|x| *x == F::ZERO), "B identity");
    Ok(quot)
}
fn opening(b: &[F], f: &[F], gamma: F, sel: &[F], qb: &[F], xi: F, bx: F, nu: F) -> Result<Vec<F>> {
    let mut d = b.to_vec();
    d[0] -= bx;
    d[0] += nu * bx * gamma;
    let z = xi.pow_vartime([H as u64]) - F::ONE;
    for i in 0..H {
        d[i] += nu * (bx * f[i] - sel[i]);
    }
    for i in 0..=H {
        d[i] -= nu * z * qb[i];
    }
    for i in (1..d.len()).rev() {
        let v = d[i];
        d[i - 1] += v * xi;
    }
    ensure!(d[0] == F::ZERO, "batched opening division");
    Ok(d[1..].to_vec())
}
// The prover uses the raw Halo2 advice rows including the six blinding rows.
// [f] is the matching linear combination of the advice commitments and
// is never opened to the lookup verifier.
pub fn prove(
    t: usize,
    dom: F,
    halo: &[u8],
    tr: &Trace,
    pad: &[Vec<F>],
    par: &Par,
    tab: &Table,
    sk: &Secrets,
    stats: &mut Accounting,
) -> Result<Vec<u8>> {
    let mut fs = Fiat::new(dom, halo, t);
    let alpha = powers(fs.challenge(b"alpha"), WIDTH[t]);
    let mut f = vec![F::ZERO; H];
    for (j, p) in alpha.iter().enumerate() {
        let k = col0(t) + j;
        for (x, y) in f.iter_mut().zip(&tr.w[k]) {
            *x += *p * *y;
        }
        for (x, y) in f[H - pad[k].len()..].iter_mut().zip(&pad[k]) {
            *x += *p * *y;
        }
    }
    let mut counts = BTreeMap::<usize, (usize, F)>::new();
    let mut sel = selector(t);
    let mut b = vec![F::ZERO; H];
    let stride = SIZES[t] / H;
    let mut ri = Vec::new();
    let mut ri_shift = Vec::new();
    for &(i, j) in &tr.requests[t] {
        ensure!(sel[i] == F::ONE && j < SIZES[t]);
        sel[i] = F::ZERO;
        let e = counts.entry(j).or_insert((0, f[i]));
        ensure!(e.1 == f[i]);
        e.0 += 1;
        let bases = sk.load(i * stride, 1, 2, stats)?;
        ri.push(bases[0]);
        ri_shift.push(bases[1]);
    }
    ensure!(sel.iter().all(|x| *x == F::ZERO));
    sel = selector(t);
    let mut l = Vec::new();
    let mut r = Vec::new();
    let mut r_shift = Vec::new();
    let mut qs = vec![Vec::with_capacity(counts.len()); WIDTH[t]];
    stats.distinct_rows = counts.len();
    let mut mult = Vec::new();
    let mut val = Vec::new();
    for (&i, &(m, x)) in &counts {
        let row = sk.load(i, 0, WIDTH[t] + 3, stats)?;
        l.push(row[0]);
        r.push(row[1]);
        r_shift.push(row[2]);
        for (column, qj) in qs.iter_mut().zip(&row[3..]) {
            column.push(*qj);
        }
        mult.push(fr(m));
        val.push(x);
    }
    let rm = fresh();
    let rs = fresh();
    let ds = fresh();
    let cm = (msm(&mult, &l) + sk.z * rm).to_affine();
    let cs = (par.get_g()[1] * rs + sk.z * ds).to_affine();
    fs.add(cm);
    fs.add(cs);
    let gamma = fs.challenge(b"gamma");
    for x in &mut val {
        *x += gamma;
    }
    val.iter_mut().batch_invert();
    let a: Vec<_> = mult.iter().zip(val).map(|(m, x)| *m * x).collect();
    for &(i, _) in &tr.requests[t] {
        b[i] = gamma + f[i];
    }
    b.iter_mut().batch_invert();
    let bi = tr.requests[t]
        .iter()
        .map(|(i, _)| b[*i])
        .collect::<Vec<_>>();
    let ra = fresh();
    let rb = [fresh(), fresh()];
    let a0 = msm(&a, &l);
    let ca = (a0 + sk.z * ra).to_affine();
    fft(&mut b, true);
    fft(&mut f, true);
    fft(&mut sel, true);
    for i in 0..2 {
        b[i] -= rb[i];
        b.push(rb[i]);
    }
    let cb = sk.commit(par, &b).to_affine();
    let qb = quotient(&b, &f, gamma, &sel)?;
    let cqb = sk.commit(par, &qb).to_affine();
    for x in [ca, cb, cqb] {
        fs.add(x);
    }
    let xi = fs.challenge(b"xi");
    let eta = fs.challenge(b"eta");
    let bx = eval_polynomial(&b, xi);
    fs.scalar(bx);
    let nu = fs.challenge(b"nu");
    let p = sk
        .commit(par, &opening(&b, &f, gamma, &sel, &qb, xi, bx, nu)?)
        .to_affine();
    // Appendix A: form [R_C] and [X^mu R_C] from their separate
    // Lagrange-derived bases before taking the difference. The constant
    // from eta*S contributes [eta*r_s*U] to the final result.
    let unshifted = msm(&a, &r) - msm(&bi, &ri);
    let shifted = msm(&a, &r_shift) - msm(&bi, &ri_shift);
    let rc = (shifted - unshifted + sk.u * (eta * rs)).to_affine();
    // The paper specifies one sparse linear combination per column.
    let start = Instant::now();
    let mut unmasked = G1::identity();
    for (column, coeff) in qs.iter().zip(&alpha) {
        unmasked += msm(&a, column) * *coeff;
    }
    stats.quotient_s = start.elapsed().as_secs_f64();
    let rt = sk.mask.iter().zip(&alpha).map(|(u, v)| *u * *v).sum::<F>();
    let ct = fold(&tab.t1, &alpha);
    let qa = (unmasked + a0 * rt + ct * ra + point(ra * gamma - rm)).to_affine();
    let inv_theta = fr(stride).invert().unwrap();
    // Divide the blinded B polynomial by Z_H. The low remainder is
    // represented on K by z*L_i^H/theta=L_(theta*i)^K. A and S have
    // only constant multiples of Z_K left in the quotient.
    let mut b_div = divide_z(&b, H);
    for x in &mut b_div {
        *x *= -inv_theta;
    }
    b_div[0] += ra + eta * ds;
    let qc = sk.commit(par, &b_div).to_affine();
    let mut bytes = Vec::new();
    for x in [cm, cs, ca, cb, cqb, p, rc, qa, qc] {
        bytes.extend_from_slice(x.to_bytes().as_ref());
    }
    bytes.extend_from_slice(&bx.to_repr());
    Ok(bytes)
}
pub fn verify(dom: F, hp: &[u8], bytes: &[u8], par: &Par, tabs: &[Table]) -> Result<()> {
    ensure!(bytes.len() == BYTES && hp.len() >= 32 * QC);
    let mut joint = Fiat::new(dom, hp, 3);
    joint.0.update(bytes);
    let mut terms = Vec::new();
    for (t, tab) in tabs.iter().enumerate() {
        let mut fs = Fiat::new(dom, hp, t);
        let alpha = powers(fs.challenge(b"alpha"), WIDTH[t]);
        // First-phase advice commitments are the first items in this pinned
        // Blake2b / SHPLONK transcript. Instance scalars are common inputs.
        let mut hp = &hp[32 * col0(t)..];
        let fc = (0..WIDTH[t])
            .map(|_| readp(&mut hp))
            .collect::<Result<Vec<_>>>()?;
        let cf = msm(&alpha, &fc);
        let ctu = msm(&alpha, &tab.t2).to_affine();
        let mut body = &bytes[320 * t..320 * (t + 1)];
        let m = readp(&mut body)?;
        let s = readp(&mut body)?;
        fs.add(m);
        fs.add(s);
        let gamma = fs.challenge(b"gamma");
        let a = readp(&mut body)?;
        let b = readp(&mut body)?;
        let qb = readp(&mut body)?;
        for x in [a, b, qb] {
            fs.add(x);
        }
        let xi = fs.challenge(b"xi");
        let eta = fs.challenge(b"eta");
        let p = readp(&mut body)?;
        let rc = readp(&mut body)?;
        let qa = readp(&mut body)?;
        let qc = readp(&mut body)?;
        let bx = readf(&mut body)?;
        fs.scalar(bx);
        let nu = fs.challenge(b"nu");
        for x in [p, rc, qa, qc] {
            fs.add(x);
        }
        let zeta = fs.challenge(b"zeta");
        let weight = joint.challenge(b"batch");
        let z2 = zeta.square();
        let d = (cf + point(gamma)) * bx - tab.sel - qb * (xi.pow_vartime([H as u64]) - F::ONE);
        let inv = fr(SIZES[t] / H).invert().unwrap();
        // A*T + gamma*A - m - QA*Z, A+eta*S-B*z/theta-X*RC-QC*Z,
        // and B-bx+nu*D-(X-xi)P combined with weights 1, zeta, zeta^2.
        terms.extend([
            (a * weight, ctu),
            ((a * (gamma + zeta) - m + s * (zeta * eta)) * weight, tab.u),
            ((-G1::from(qa) - qc * zeta) * weight, tab.zu),
            (b * (-zeta * weight * inv), tab.shift),
            ((rc * (-zeta) - p * z2) * weight, par.s_g2()),
            (
                (G1::from(b) - point(bx) + d * nu + p * xi) * (z2 * weight),
                par.g2(),
            ),
        ]);
    }
    ensure!(pair(&terms), "CQ pairing");
    Ok(())
}
