use std::alloc::{GlobalAlloc, Layout as AllocLayout, System};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use flock_prover::bits::transpose_8_u64s_to_64_bytes;
use flock_prover::challenger::{Challenger, FsChallenger};
use flock_prover::field::F128;
use flock_prover::pcs::{
    self, DirectEqInd, LOG_PACKING, PackedDirectClaim, PackedDirectClaimRef, PcsParams,
};
use flock_prover::proof::R1csProofLigerito;
use flock_prover::proof_io::R1csProofBundleLigerito;
use flock_prover::r1cs::{BlockR1cs, SparseBinaryMatrix, WitnessLayout};
use flock_prover::verifier;
use rayon::prelude::*;
use serde::Serialize;

struct PeakAlloc;
static CUR: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for PeakAlloc {
    unsafe fn alloc(&self, layout: AllocLayout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if !p.is_null() {
            let c = CUR.fetch_add(layout.size(), Ordering::Relaxed) + layout.size();
            PEAK.fetch_max(c, Ordering::Relaxed);
        }
        p
    }

    unsafe fn dealloc(&self, p: *mut u8, layout: AllocLayout) {
        unsafe { System.dealloc(p, layout) };
        CUR.fetch_sub(layout.size(), Ordering::Relaxed);
    }

    unsafe fn realloc(&self, p: *mut u8, layout: AllocLayout, new_size: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, layout, new_size) };
        if !q.is_null() {
            if new_size >= layout.size() {
                let delta = new_size - layout.size();
                let c = CUR.fetch_add(delta, Ordering::Relaxed) + delta;
                PEAK.fetch_max(c, Ordering::Relaxed);
            } else {
                CUR.fetch_sub(layout.size() - new_size, Ordering::Relaxed);
            }
        }
        q
    }
}

#[global_allocator]
static ALLOC: PeakAlloc = PeakAlloc;

fn peak_allocated_gib() -> f64 {
    PEAK.load(Ordering::Relaxed) as f64 / (1024.0 * 1024.0 * 1024.0)
}

fn peak_rss_gib() -> f64 {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } != 0 {
        return 0.0;
    }
    let rss = unsafe { usage.assume_init() }.ru_maxrss as f64;
    #[cfg(target_os = "macos")]
    {
        rss / (1024.0 * 1024.0 * 1024.0)
    }
    #[cfg(not(target_os = "macos"))]
    {
        rss / (1024.0 * 1024.0)
    }
}

type Expr = Vec<usize>;

#[derive(Clone, Copy, Debug)]
enum GateBucket {
    Subtraction,
    Squaring,
    Accumulation,
    Comparison,
    Other,
}

#[derive(Clone, Debug, Default, Serialize)]
struct CircuitStats {
    xor_gates: usize,
    and_gates: usize,
    subtraction_ands: usize,
    squaring_ands: usize,
    accumulation_ands: usize,
    comparison_ands: usize,
    linear_rows: usize,
    nonlinear_rows: usize,
}

impl CircuitStats {
    fn add_and(&mut self, bucket: GateBucket) {
        self.and_gates += 1;
        self.nonlinear_rows += 1;
        match bucket {
            GateBucket::Subtraction => self.subtraction_ands += 1,
            GateBucket::Squaring => self.squaring_ands += 1,
            GateBucket::Accumulation => self.accumulation_ands += 1,
            GateBucket::Comparison => self.comparison_ands += 1,
            GateBucket::Other => {}
        }
    }

    fn add_linear(&mut self) {
        self.xor_gates += 1;
        self.linear_rows += 1;
    }
}

#[derive(Clone, Debug)]
struct CircuitConfig {
    dimension: usize,
    coord_bits: usize,
    diff_bits: usize,
    square_bits: usize,
    dist_bits: usize,
}

#[derive(Clone, Debug)]
struct CircuitShape {
    config: CircuitConfig,
    r1cs: BlockR1cs,
    pcs_params: PcsParams,
    a_rows: Vec<Vec<usize>>,
    b_rows: Vec<Vec<usize>>,
    eval_order: Vec<usize>,
    public_bits_len: usize,
    public_region_words: usize,
    public_region_word_log: usize,
    const_pos: usize,
    query_bits: Vec<Vec<usize>>,
    theta_bits: Vec<usize>,
    final_borrow_slot: usize,
    private_bits: Vec<Vec<usize>>,
    useful_bits: usize,
    k_log: usize,
    n_log: usize,
    stats: CircuitStats,
}

struct ShapeBuilder {
    cfg: CircuitConfig,
    next: usize,
    const_pos: usize,
    a_rows: Vec<Vec<usize>>,
    b_rows: Vec<Vec<usize>>,
    row_set: Vec<bool>,
    eval_order: Vec<usize>,
    query_bits: Vec<Vec<usize>>,
    theta_bits: Vec<usize>,
    final_borrow_slot: usize,
    private_bits: Vec<Vec<usize>>,
    stats: CircuitStats,
}

fn xor_dedup(mut v: Vec<usize>) -> Vec<usize> {
    v.sort_unstable();
    let mut out = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        let x = v[i];
        let mut n = 0;
        while i < v.len() && v[i] == x {
            n += 1;
            i += 1;
        }
        if n & 1 == 1 {
            out.push(x);
        }
    }
    out
}

fn xor_exprs(exprs: &[&Expr]) -> Expr {
    let mut out = Vec::new();
    for e in exprs {
        out.extend_from_slice(e);
    }
    xor_dedup(out)
}

fn ceil_log2_usize(x: usize) -> usize {
    assert!(x > 0);
    usize::BITS as usize - (x - 1).leading_zeros() as usize
}

fn signed_bits_for_abs_bound(bound: i128) -> usize {
    let bound = bound.unsigned_abs();
    let mut bits = 1usize;
    while bits < 127 && bound >= (1u128 << (bits - 1)) {
        bits += 1;
    }
    bits
}

fn derive_widths(
    original_d: usize,
    original_coord_bits: usize,
    projected_dim: usize,
    projected_coord_bits: usize,
) -> CircuitConfig {
    let coord_bits = if projected_coord_bits > 0 {
        projected_coord_bits
    } else {
        let projected_abs_bound = (original_d as i128) * (1i128 << (original_coord_bits - 1));
        signed_bits_for_abs_bound(projected_abs_bound)
    };
    let diff_bits = coord_bits + 1;
    let square_bits = if projected_coord_bits > 0 {
        coord_bits
    } else {
        diff_bits
    };
    let dist_bits = if projected_coord_bits > 0 {
        let max_delta = (1u128 << coord_bits) - 1;
        let max_distance = projected_dim as u128 * max_delta * max_delta;
        (u128::BITS - max_distance.leading_zeros()) as usize
    } else {
        2 * (diff_bits - 1) + ceil_log2_usize(projected_dim) + 1
    };
    CircuitConfig {
        dimension: projected_dim,
        coord_bits,
        diff_bits,
        square_bits,
        dist_bits,
    }
}

impl ShapeBuilder {
    fn new(cfg: CircuitConfig) -> Self {
        Self {
            cfg,
            next: 0,
            const_pos: 0,
            a_rows: Vec::new(),
            b_rows: Vec::new(),
            row_set: Vec::new(),
            eval_order: Vec::new(),
            query_bits: Vec::new(),
            theta_bits: Vec::new(),
            final_borrow_slot: 0,
            private_bits: Vec::new(),
            stats: CircuitStats::default(),
        }
    }

    fn zero(&self) -> Expr {
        Vec::new()
    }

    fn one(&self) -> Expr {
        vec![self.const_pos]
    }

    fn slot_expr(slot: usize) -> Expr {
        vec![slot]
    }

    fn alloc(&mut self) -> usize {
        let slot = self.next;
        self.next += 1;
        self.a_rows.push(Vec::new());
        self.b_rows.push(Vec::new());
        self.row_set.push(false);
        slot
    }

    fn alloc_until(&mut self, target: usize) {
        while self.next < target {
            self.alloc();
        }
    }

    fn set_row(&mut self, slot: usize, a: Expr, b: Expr) {
        assert!(slot < self.next);
        assert!(
            !self.row_set[slot],
            "slot {slot} row set twice in far_flo circuit"
        );
        self.a_rows[slot] = a;
        self.b_rows[slot] = b;
        self.row_set[slot] = true;
        self.eval_order.push(slot);
    }

    fn input_slot(&mut self) -> usize {
        let slot = self.alloc();
        self.set_row(slot, Self::slot_expr(slot), self.one());
        self.stats.add_linear();
        slot
    }

    fn lin_into(&mut self, slot: usize, expr: Expr) {
        self.set_row(slot, expr, self.one());
        self.stats.add_linear();
    }

    fn lin(&mut self, expr: Expr) -> Expr {
        let slot = self.alloc();
        self.lin_into(slot, expr);
        Self::slot_expr(slot)
    }

    fn product(&mut self, a: Expr, b: Expr, bucket: GateBucket) -> Expr {
        let slot = self.alloc();
        self.set_row(slot, a, b);
        self.stats.add_and(bucket);
        Self::slot_expr(slot)
    }

    fn add_bits(
        &mut self,
        x: &[Expr],
        y: &[Expr],
        init_carry: Expr,
        width: usize,
        bucket: GateBucket,
    ) -> Vec<Expr> {
        assert!(x.len() >= width);
        assert!(y.len() >= width);
        let mut out = Vec::with_capacity(width);
        let mut carry = init_carry;
        for i in 0..width {
            let sum = xor_exprs(&[&x[i], &y[i], &carry]);
            out.push(self.lin(sum));
            if i + 1 < width {
                let left = xor_exprs(&[&x[i], &carry]);
                let right = xor_exprs(&[&y[i], &carry]);
                let aux = self.product(left, right, bucket);
                carry = xor_exprs(&[&carry, &aux]);
            }
        }
        out
    }

    fn full_adder(&mut self, a: Expr, b: Expr, c: Expr) -> (Expr, Expr) {
        let sum = self.lin(xor_exprs(&[&a, &b, &c]));
        let ab = self.product(a.clone(), b.clone(), GateBucket::Accumulation);
        let axb = xor_exprs(&[&a, &b]);
        let t = self.product(axb, c, GateBucket::Accumulation);
        let carry = self.lin(xor_exprs(&[&ab, &t]));
        (sum, carry)
    }

    fn compress_weighted_terms(&mut self, mut cols: Vec<Vec<Expr>>, width: usize) -> Vec<Expr> {
        cols.resize(width + 2, Vec::new());
        for pos in 0..width {
            while cols[pos].len() >= 3 {
                let c = cols[pos].pop().unwrap();
                let b = cols[pos].pop().unwrap();
                let a = cols[pos].pop().unwrap();
                let (sum, carry) = self.full_adder(a, b, c);
                cols[pos].push(sum);
                cols[pos + 1].push(carry);
            }
        }
        assert!(
            cols[width..].iter().all(Vec::is_empty),
            "distance width is too small for generated weighted terms"
        );

        let mut a = vec![self.zero(); width];
        let mut b = vec![self.zero(); width];
        for pos in 0..width {
            assert!(cols[pos].len() <= 2);
            if let Some(x) = cols[pos].first() {
                a[pos] = x.clone();
            }
            if let Some(x) = cols[pos].get(1) {
                b[pos] = x.clone();
            }
        }
        self.add_bits(&a, &b, self.zero(), width, GateBucket::Accumulation)
    }

    fn build(mut self, logical_n: usize) -> CircuitShape {
        assert!(self.cfg.dimension > 0);
        assert!(self.cfg.coord_bits > 1);
        assert!(self.cfg.diff_bits > self.cfg.coord_bits);

        self.const_pos = self.alloc();
        assert_eq!(self.const_pos, 0);
        self.set_row(self.const_pos, self.one(), self.one());
        self.stats.add_and(GateBucket::Other);

        for _ in 0..self.cfg.dimension {
            let mut bits = Vec::with_capacity(self.cfg.coord_bits);
            for _ in 0..self.cfg.coord_bits {
                bits.push(self.input_slot());
            }
            self.query_bits.push(bits);
        }
        for _ in 0..self.cfg.dist_bits {
            let slot = self.input_slot();
            self.theta_bits.push(slot);
        }
        self.final_borrow_slot = self.alloc();

        let public_bits_len = self.next;
        let public_words = public_bits_len.div_ceil(128).next_power_of_two();
        let public_region_word_log = public_words.trailing_zeros() as usize;
        self.alloc_until(public_words * 128);

        for _ in 0..self.cfg.dimension {
            let mut bits = Vec::with_capacity(self.cfg.coord_bits);
            for _ in 0..self.cfg.coord_bits {
                bits.push(self.input_slot());
            }
            self.private_bits.push(bits);
        }

        let mut weighted_cols =
            vec![
                Vec::<Expr>::new();
                2 * self.cfg.diff_bits + ceil_log2_usize(self.cfg.dimension) + 4
            ];
        for j in 0..self.cfg.dimension {
            let s_sign = Self::slot_expr(self.private_bits[j][self.cfg.coord_bits - 1]);
            let q_sign = Self::slot_expr(self.query_bits[j][self.cfg.coord_bits - 1]);
            let mut s_ext = Vec::with_capacity(self.cfg.diff_bits);
            let mut not_q_ext = Vec::with_capacity(self.cfg.diff_bits);
            for bit in 0..self.cfg.diff_bits {
                let s_bit = if bit < self.cfg.coord_bits {
                    Self::slot_expr(self.private_bits[j][bit])
                } else {
                    s_sign.clone()
                };
                let q_bit = if bit < self.cfg.coord_bits {
                    Self::slot_expr(self.query_bits[j][bit])
                } else {
                    q_sign.clone()
                };
                s_ext.push(s_bit);
                not_q_ext.push(xor_exprs(&[&q_bit, &self.one()]));
            }

            let delta = self.add_bits(
                &s_ext,
                &not_q_ext,
                self.one(),
                self.cfg.diff_bits,
                GateBucket::Subtraction,
            );

            let sign = delta[self.cfg.diff_bits - 1].clone();
            let mut abs_input = Vec::with_capacity(self.cfg.diff_bits);
            for bit in &delta {
                abs_input.push(xor_exprs(&[bit, &sign]));
            }
            let zero = vec![self.zero(); self.cfg.diff_bits];
            let abs = self.add_bits(
                &abs_input,
                &zero,
                sign,
                self.cfg.diff_bits,
                GateBucket::Subtraction,
            );

            for u in 0..self.cfg.square_bits {
                weighted_cols[2 * u].push(abs[u].clone());
                for v in (u + 1)..self.cfg.square_bits {
                    let cross = self.product(abs[u].clone(), abs[v].clone(), GateBucket::Squaring);
                    weighted_cols[u + v + 1].push(cross);
                }
            }
        }

        let distance_bits = self.compress_weighted_terms(weighted_cols, self.cfg.dist_bits);

        let mut borrow = self.zero();
        for bit in 0..self.cfg.dist_bits {
            let d = distance_bits[bit].clone();
            let y = Self::slot_expr(self.theta_bits[bit]);
            let left = xor_exprs(&[&d, &y]);
            let right = xor_exprs(&[&d, &borrow]);
            let prod = self.product(left, right, GateBucket::Comparison);
            let next_borrow = xor_exprs(&[&prod, &d, &y, &borrow]);
            if bit + 1 == self.cfg.dist_bits {
                self.lin_into(self.final_borrow_slot, next_borrow);
            } else {
                borrow = self.lin(next_borrow);
            }
        }

        let useful_bits = self.next;
        let k_log = ceil_log2_usize(useful_bits).max(LOG_PACKING);
        let k = 1usize << k_log;
        let n_log = min_n_log(logical_n);
        self.a_rows.resize(k, Vec::new());
        self.b_rows.resize(k, Vec::new());

        let a_0 = SparseBinaryMatrix {
            num_rows: k,
            num_cols: k,
            rows: self.a_rows.clone(),
        };
        let b_0 = SparseBinaryMatrix {
            num_rows: k,
            num_cols: k,
            rows: self.b_rows.clone(),
        };
        let c_0 = SparseBinaryMatrix {
            num_rows: k,
            num_cols: k,
            rows: (0..k).map(|i| vec![i]).collect(),
        };
        let r1cs = BlockR1cs {
            m: k_log + n_log,
            k_log,
            k_skip: 6,
            useful_bits,
            a_0,
            b_0,
            c_0,
            layout: WitnessLayout::RowMajor,
            const_pin: Some(self.const_pos),
            digest_cache: std::sync::OnceLock::new(),
            csc_cache: std::sync::OnceLock::new(),
        };
        r1cs.csc_lincheck_circuit();
        flock_prover::scratch::prewarm_prover(r1cs.m);
        let profile = flock_prover::pcs::ligerito::LigeritoProfile::Fast;
        let pcs_params = PcsParams {
            m: r1cs.m,
            log_inv_rate: profile.log_inv_rate(),
            log_batch_size: 6,
            profile,
            merkle_hash: Default::default(),
        };

        CircuitShape {
            config: self.cfg,
            r1cs,
            pcs_params,
            a_rows: self.a_rows,
            b_rows: self.b_rows,
            eval_order: self.eval_order,
            public_bits_len,
            public_region_words: public_words,
            public_region_word_log,
            const_pos: self.const_pos,
            query_bits: self.query_bits,
            theta_bits: self.theta_bits,
            final_borrow_slot: self.final_borrow_slot,
            private_bits: self.private_bits,
            useful_bits,
            k_log,
            n_log,
            stats: self.stats,
        }
    }
}

fn min_n_log(n: usize) -> usize {
    assert!(n > 0);
    n.max(8).next_power_of_two().trailing_zeros() as usize
}

fn eval_expr(z: &[bool], expr: &[usize]) -> bool {
    expr.iter().fold(false, |acc, &idx| acc ^ z[idx])
}

fn set_bit(buf: &mut [u64], bit: usize, value: bool) {
    if value {
        buf[bit >> 6] |= 1u64 << (bit & 63);
    }
}

fn encode_signed_bits(value: i64, width: usize) -> Result<Vec<bool>, String> {
    if width >= 63 {
        return Err(format!("width {width} is too large for i64 encoding"));
    }
    let min = -(1i64 << (width - 1));
    let max = (1i64 << (width - 1)) - 1;
    if value < min || value > max {
        return Err(format!(
            "value {value} does not fit signed {width}-bit range [{min}, {max}]"
        ));
    }
    let raw = if value < 0 {
        ((1i128 << width) + value as i128) as u128
    } else {
        value as u128
    };
    Ok((0..width).map(|i| ((raw >> i) & 1) == 1).collect())
}

fn encode_unsigned_bits(value: u128, width: usize) -> Result<Vec<bool>, String> {
    if width < 128 && value >= (1u128 << width) {
        return Err(format!(
            "value {value} does not fit unsigned {width}-bit range"
        ));
    }
    Ok((0..width).map(|i| ((value >> i) & 1) == 1).collect())
}

fn public_bits(
    shape: &CircuitShape,
    query: &[i64],
    theta_plus_one: u128,
) -> Result<Vec<bool>, String> {
    if query.len() != shape.config.dimension {
        return Err(format!(
            "query dimension {} does not match circuit dimension {}",
            query.len(),
            shape.config.dimension
        ));
    }
    let mut bits = vec![false; shape.public_region_words * 128];
    bits[shape.const_pos] = true;
    for (j, &value) in query.iter().enumerate() {
        let enc = encode_signed_bits(value, shape.config.coord_bits)?;
        for (b, bit) in enc.into_iter().enumerate() {
            bits[shape.query_bits[j][b]] = bit;
        }
    }
    let theta = encode_unsigned_bits(theta_plus_one, shape.config.dist_bits)?;
    for (b, bit) in theta.into_iter().enumerate() {
        bits[shape.theta_bits[b]] = bit;
    }
    bits[shape.final_borrow_slot] = false;
    Ok(bits)
}

fn build_block_bool_witness(
    shape: &CircuitShape,
    public: &[bool],
    vector: &[i64],
) -> Result<Vec<bool>, String> {
    if vector.len() != shape.config.dimension {
        return Err(format!(
            "vector dimension {} does not match circuit dimension {}",
            vector.len(),
            shape.config.dimension
        ));
    }
    let k = 1usize << shape.k_log;
    let mut z = vec![false; k];
    z[..public.len()].copy_from_slice(public);
    for (j, &value) in vector.iter().enumerate() {
        let enc = encode_signed_bits(value, shape.config.coord_bits)?;
        for (b, bit) in enc.into_iter().enumerate() {
            z[shape.private_bits[j][b]] = bit;
        }
    }
    for &row in &shape.eval_order {
        let a = eval_expr(&z, &shape.a_rows[row]);
        let b = eval_expr(&z, &shape.b_rows[row]);
        z[row] = a & b;
    }
    Ok(z)
}

fn write_block_ab(
    shape: &CircuitShape,
    public: &[bool],
    vector: &[i64],
    z_words: &mut [u64],
    a_words: &mut [u64],
    b_words: &mut [u64],
) -> Result<(), String> {
    let z = build_block_bool_witness(shape, public, vector)?;
    for row in 0..shape.useful_bits {
        set_bit(z_words, row, z[row]);
        set_bit(a_words, row, eval_expr(&z, &shape.a_rows[row]));
        set_bit(b_words, row, eval_expr(&z, &shape.b_rows[row]));
    }
    Ok(())
}

fn generate_witness_ab(
    shape: &CircuitShape,
    vectors: &[Vec<i64>],
    public: &[bool],
) -> Result<(Vec<F128>, Vec<F128>, Vec<F128>, Vec<u8>), String> {
    let n_total = 1usize << shape.n_log;
    let logical_n = vectors.len();
    if logical_n > n_total {
        return Err(format!(
            "{} vectors exceed padded capacity {}",
            logical_n, n_total
        ));
    }
    if logical_n == 0 {
        return Err("empty projected database".to_string());
    }

    let k = 1usize << shape.k_log;
    let f128_per_block = k / 128;
    let u64_per_block = k / 64;
    let total_f128 = n_total * f128_per_block;
    let mut z = vec![F128::ZERO; total_f128];
    let mut a = vec![F128::ZERO; total_f128];
    let mut b = vec![F128::ZERO; total_f128];
    let mut z_lincheck = vec![0u8; (n_total / 8) * k];
    let padding = &vectors[0];

    z.par_chunks_mut(8 * f128_per_block)
        .zip(a.par_chunks_mut(8 * f128_per_block))
        .zip(b.par_chunks_mut(8 * f128_per_block))
        .zip(z_lincheck.par_chunks_mut(k))
        .enumerate()
        .try_for_each(
            |(g, (((z_grp, a_grp), b_grp), stripe))| -> Result<(), String> {
                for k_in in 0..8 {
                    let global_idx = 8 * g + k_in;
                    let vector = vectors.get(global_idx).unwrap_or(padding);
                    let z_chunk = &mut z_grp[k_in * f128_per_block..(k_in + 1) * f128_per_block];
                    let a_chunk = &mut a_grp[k_in * f128_per_block..(k_in + 1) * f128_per_block];
                    let b_chunk = &mut b_grp[k_in * f128_per_block..(k_in + 1) * f128_per_block];
                    let z_u64 = unsafe {
                        std::slice::from_raw_parts_mut(
                            z_chunk.as_mut_ptr() as *mut u64,
                            z_chunk.len() * 2,
                        )
                    };
                    let a_u64 = unsafe {
                        std::slice::from_raw_parts_mut(
                            a_chunk.as_mut_ptr() as *mut u64,
                            a_chunk.len() * 2,
                        )
                    };
                    let b_u64 = unsafe {
                        std::slice::from_raw_parts_mut(
                            b_chunk.as_mut_ptr() as *mut u64,
                            b_chunk.len() * 2,
                        )
                    };
                    write_block_ab(shape, public, vector, z_u64, a_u64, b_u64)?;
                }

                let z_u64_all = unsafe {
                    std::slice::from_raw_parts(z_grp.as_ptr() as *const u64, z_grp.len() * 2)
                };
                for i in 0..u64_per_block {
                    let lanes = [
                        z_u64_all[i],
                        z_u64_all[u64_per_block + i],
                        z_u64_all[2 * u64_per_block + i],
                        z_u64_all[3 * u64_per_block + i],
                        z_u64_all[4 * u64_per_block + i],
                        z_u64_all[5 * u64_per_block + i],
                        z_u64_all[6 * u64_per_block + i],
                        z_u64_all[7 * u64_per_block + i],
                    ];
                    transpose_8_u64s_to_64_bytes(&lanes, &mut stripe[i * 64..i * 64 + 64]);
                }
                Ok(())
            },
        )?;

    Ok((z, a, b, z_lincheck))
}

fn build_eq_table(point: &[F128]) -> Vec<F128> {
    flock_prover::zerocheck::univariate_skip::build_eq(point)
}

fn sample_public_claim<Ch: Challenger>(
    shape: &CircuitShape,
    public: &[bool],
    challenger: &mut Ch,
) -> (Vec<F128>, F128) {
    let tau = challenger.sample_f128_vec(shape.public_region_word_log);
    let rho = challenger.sample_f128_vec(shape.n_log);
    let word_coords = shape.k_log - LOG_PACKING;
    let mut point = Vec::with_capacity(word_coords + shape.n_log);
    point.extend_from_slice(&tau);
    point.extend(std::iter::repeat_n(
        F128::ZERO,
        word_coords - shape.public_region_word_log,
    ));
    point.extend_from_slice(&rho);

    let eq_tau = build_eq_table(&tau);
    let mut value = F128::ZERO;
    for word in 0..shape.public_region_words {
        let mut packed = F128::ZERO;
        for bit in 0..128 {
            if public[word * 128 + bit] {
                if bit < 64 {
                    packed.lo |= 1u64 << bit;
                } else {
                    packed.hi |= 1u64 << (bit - 64);
                }
            }
        }
        value += eq_tau[word] * packed;
    }
    (point, value)
}

fn x_outer_full(claim: &flock_prover::proof::ZClaim) -> Vec<F128> {
    let mut out = Vec::with_capacity(claim.point.x_inner_rest.len() + claim.point.x_outer.len());
    out.extend_from_slice(&claim.point.x_inner_rest);
    out.extend_from_slice(&claim.point.x_outer);
    out
}

#[derive(Default, Clone, Copy, Debug, Serialize)]
struct Timings {
    witness_gen_sec: f64,
    core_prover_sec: f64,
    pcs_open_sec: f64,
    prover_time_sec: f64,
    verifier_time_sec: f64,
    native_time_sec: f64,
}

fn direct_public_claim_value(shape: &CircuitShape, z_packed: &[F128], point: &[F128]) -> F128 {
    let tau = &point[..shape.public_region_word_log];
    let rho = &point[shape.k_log - LOG_PACKING..];
    let eq_tau = build_eq_table(tau);
    let eq_rho = build_eq_table(rho);
    let block_words = 1usize << (shape.k_log - LOG_PACKING);
    let mut out = F128::ZERO;
    for (inst, &inst_w) in eq_rho.iter().enumerate() {
        let base = inst * block_words;
        for (word, &word_w) in eq_tau.iter().enumerate() {
            out += inst_w * word_w * z_packed[base + word];
        }
    }
    out
}

fn prove_with_public(
    shape: &CircuitShape,
    vectors: &[Vec<i64>],
    public: &[bool],
    quantized: bool,
) -> Result<(R1csProofLigerito, pcs::Commitment, Timings), String> {
    let mut timings = Timings::default();
    let t = Instant::now();
    let (z, a, b, z_lc) = generate_witness_ab(shape, vectors, public)?;
    timings.witness_gen_sec = t.elapsed().as_secs_f64();

    let domain: &[u8] = if quantized {
        b"far-flo-qjl-v1"
    } else {
        b"far-flo-jl-v0"
    };
    let mut challenger = FsChallenger::new(domain);
    let lc_circuit = shape.r1cs.csc_lincheck_circuit();
    let t = Instant::now();
    let core = flock_prover::prover::prove_fast_core(
        &shape.r1cs,
        &shape.pcs_params,
        z,
        a,
        b,
        z_lc,
        lc_circuit,
        &mut challenger,
    );
    timings.core_prover_sec = t.elapsed().as_secs_f64();

    let (public_point, public_value) = sample_public_claim(shape, public, &mut challenger);
    let direct_public_value =
        direct_public_claim_value(shape, &core.z_packed, public_point.as_slice());
    if direct_public_value != public_value {
        return Err(format!(
            "public binding value mismatch: computed public value {public_value:?}, witness opens to {direct_public_value:?}"
        ));
    }
    let public_claim = PackedDirectClaim {
        eq_ind: DirectEqInd::Sparse(flock_prover::pcs::ring_switch::build_eq_sparse(
            &public_point,
        )),
        point: public_point,
        value: public_value,
    };

    let ab_x = x_outer_full(&core.ab);
    let c_x = x_outer_full(&core.c);
    let padding = shape.r1cs.padding_spec();
    let lig_config = shape
        .pcs_params
        .ligerito_prover_config()
        .map_err(|e| format!("Ligerito prover config: {e}"))?;
    let flock_prover::prover::ProveCore {
        zc_proof,
        lc_proof,
        ab,
        c,
        commitment,
        prover_data,
        z_packed,
        s_hat_v_ab,
        s_hat_v_c,
    } = core;
    let pre_ab = s_hat_v_ab.as_deref();
    let pre_c = Some(s_hat_v_c.as_slice());
    let t = Instant::now();
    let pcs_open = flock_prover::pcs::open_batch_mixed_ligerito_with_precomputed_s_hat_v(
        z_packed,
        &prover_data,
        &commitment,
        &[ab_x.as_slice(), c_x.as_slice()],
        &[pre_ab, pre_c],
        &[public_claim],
        &padding,
        &lig_config,
        &mut challenger,
    );
    timings.pcs_open_sec = t.elapsed().as_secs_f64();
    timings.prover_time_sec =
        timings.witness_gen_sec + timings.core_prover_sec + timings.pcs_open_sec;
    let proof = R1csProofLigerito {
        zerocheck: zc_proof,
        lincheck: lc_proof,
        pcs_open,
    };
    let _ = (ab, c);
    Ok((proof, commitment, timings))
}

fn verify_with_public(
    shape: &CircuitShape,
    commitment: &pcs::Commitment,
    proof: &R1csProofLigerito,
    public: &[bool],
    quantized: bool,
) -> Result<(), String> {
    let domain: &[u8] = if quantized {
        b"far-flo-qjl-v1"
    } else {
        b"far-flo-jl-v0"
    };
    let mut challenger = FsChallenger::new(domain);
    let lc_circuit = shape.r1cs.csc_lincheck_circuit();
    let (ab, c) = verifier::verify_core(
        &shape.r1cs,
        &proof.zerocheck,
        &proof.lincheck,
        commitment,
        lc_circuit,
        &mut challenger,
    )
    .map_err(|e| format!("base R1CS zerocheck/lincheck rejected: {e:?}"))?;

    let (public_point, public_value) = sample_public_claim(shape, public, &mut challenger);
    let ab_x = x_outer_full(&ab);
    let c_x = x_outer_full(&c);
    let pd = PackedDirectClaimRef {
        point: &public_point,
        value: public_value,
    };
    let lig_config = shape
        .pcs_params
        .ligerito_verifier_config()
        .map_err(|e| format!("Ligerito verifier config: {e}"))?;
    flock_prover::pcs::verify_opening_batch_ligerito_mixed(
        commitment,
        &[ab.value, c.value],
        &[ab.point.z_skip, c.point.z_skip],
        &[ab_x.as_slice(), c_x.as_slice()],
        &[pd],
        &proof.pcs_open,
        &lig_config,
        &mut challenger,
    )
    .map_err(|e| format!("mixed PCS opening rejected: {e:?}"))
}

fn native_check(vectors: &[Vec<i64>], query: &[i64], theta: u128) -> (bool, usize, u128) {
    let mut best_i = 0usize;
    let mut best = u128::MAX;
    for (i, row) in vectors.iter().enumerate() {
        let mut dist = 0u128;
        for (&x, &q) in row.iter().zip(query.iter()) {
            let d = x as i128 - q as i128;
            dist += (d * d) as u128;
        }
        if dist < best {
            best = dist;
            best_i = i;
        }
    }
    (best > theta, best_i, best)
}

fn read_vectors(path: &Path) -> Result<Vec<Vec<i64>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    let mut rows = Vec::new();
    for (line_no, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let row = line
            .split_whitespace()
            .map(|x| {
                x.parse::<i64>().map_err(|e| {
                    format!(
                        "{}:{} invalid integer {x}: {e}",
                        path.display(),
                        line_no + 1
                    )
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        rows.push(row);
    }
    Ok(rows)
}

#[derive(Default)]
struct Args {
    projected_db: PathBuf,
    projected_query: PathBuf,
    json_out: PathBuf,
    logical_n: usize,
    original_d: usize,
    original_coord_bits: usize,
    projected_dim: usize,
    radius_squared: u128,
    threshold: u128,
    quantization_divisor: u64,
    projected_coord_bits: usize,
}

fn parse_args() -> Result<Args, String> {
    let mut args = Args {
        logical_n: 100000,
        original_d: 128,
        original_coord_bits: 8,
        projected_dim: 64,
        ..Args::default()
    };
    let mut it = std::env::args().skip(1).peekable();
    while let Some(flag) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("{flag} requires a value"));
        match flag.as_str() {
            "--projected-db" => args.projected_db = PathBuf::from(val()?),
            "--projected-query" => args.projected_query = PathBuf::from(val()?),
            "--json-out" => args.json_out = PathBuf::from(val()?),
            "--logical-n" => {
                args.logical_n = val()?.parse().map_err(|e| format!("--logical-n: {e}"))?
            }
            "--original-d" => {
                args.original_d = val()?.parse().map_err(|e| format!("--original-d: {e}"))?
            }
            "--original-coord-bits" => {
                args.original_coord_bits = val()?
                    .parse()
                    .map_err(|e| format!("--original-coord-bits: {e}"))?
            }
            "--projected-dim" => {
                args.projected_dim = val()?
                    .parse()
                    .map_err(|e| format!("--projected-dim: {e}"))?
            }
            "--radius-squared" => {
                args.radius_squared = val()?
                    .parse()
                    .map_err(|e| format!("--radius-squared: {e}"))?
            }
            "--threshold" => {
                args.threshold = val()?.parse().map_err(|e| format!("--threshold: {e}"))?
            }
            "--quantization-divisor" => {
                args.quantization_divisor = val()?
                    .parse()
                    .map_err(|e| format!("--quantization-divisor: {e}"))?
            }
            "--projected-coord-bits" => {
                args.projected_coord_bits = val()?
                    .parse()
                    .map_err(|e| format!("--projected-coord-bits: {e}"))?
            }
            "--help" | "-h" => return Err(usage()),
            other => return Err(format!("unknown flag {other}\n{}", usage())),
        }
    }
    if args.projected_db.as_os_str().is_empty()
        || args.projected_query.as_os_str().is_empty()
        || args.json_out.as_os_str().is_empty()
    {
        return Err(usage());
    }
    Ok(args)
}

fn usage() -> String {
    "Usage: far_flo --projected-db FILE --projected-query FILE --threshold INT --json-out FILE [--logical-n N] [--original-d D] [--original-coord-bits B] [--projected-dim M] [--radius-squared R] [--quantization-divisor D --projected-coord-bits B]".to_string()
}

#[derive(Serialize)]
struct Metrics {
    method: &'static str,
    backend: &'static str,
    logical_n: usize,
    padded_n: usize,
    padding_instances: usize,
    original_d: usize,
    projected_dim: usize,
    original_coord_bits: usize,
    projected_coord_bits: usize,
    diff_bits: usize,
    dist_bits: usize,
    radius_squared: u128,
    projected_threshold: u128,
    quantization_divisor: u64,
    quantization_rounding: &'static str,
    base_r1cs_rows: usize,
    base_r1cs_cols: usize,
    base_r1cs_padded_dim: usize,
    witness_bits_per_instance: usize,
    public_bits: usize,
    public_region_words: usize,
    xor_gates: usize,
    and_gates: usize,
    subtraction_ands: usize,
    squaring_ands: usize,
    accumulation_ands: usize,
    comparison_ands: usize,
    witness_gen_sec: f64,
    core_prover_sec: f64,
    pcs_open_sec: f64,
    prover_time_sec: f64,
    verifier_time_sec: f64,
    native_time_sec: f64,
    proof_size_bytes: usize,
    proof_size_kb: f64,
    proof_bundle_bytes: usize,
    public_payload_bytes: usize,
    peak_ram_gib: f64,
    peak_allocated_gib: f64,
    memory_metric: &'static str,
    vectors_per_second: f64,
    coordinates_per_second: f64,
    and_constraints_per_second: f64,
    native_vectors_per_second: f64,
    prover_native_overhead: f64,
    nearest_projected_index: usize,
    nearest_projected_distance_squared: u128,
    all_projected_distances_far: bool,
    public_binding_included: bool,
    proof_valid: bool,
    verify_error: Option<String>,
}

fn run() -> Result<(), String> {
    let args = parse_args()?;
    let _ = flock_prover::init_perf_thread_pool();
    let vectors = read_vectors(&args.projected_db)?;
    let query_rows = read_vectors(&args.projected_query)?;
    if query_rows.len() != 1 {
        return Err(format!(
            "{} must contain exactly one projected query row",
            args.projected_query.display()
        ));
    }
    let query = &query_rows[0];
    let quantized = args.quantization_divisor > 0;
    if quantized != (args.projected_coord_bits > 0) {
        return Err(
            "quantization-divisor and projected-coord-bits must be supplied together".to_string(),
        );
    }
    if args.projected_coord_bits >= 63 {
        return Err("projected-coord-bits must be less than 63".to_string());
    }
    if vectors.len() != args.logical_n {
        return Err(format!(
            "projected db has {} rows but --logical-n is {}",
            vectors.len(),
            args.logical_n
        ));
    }
    let cfg = derive_widths(
        args.original_d,
        args.original_coord_bits,
        args.projected_dim,
        args.projected_coord_bits,
    );
    if query.len() != cfg.dimension || vectors.iter().any(|v| v.len() != cfg.dimension) {
        return Err(format!(
            "projected vectors must all have dimension {}; query has {}",
            cfg.dimension,
            query.len()
        ));
    }
    if quantized {
        let low = -(1i64 << (cfg.coord_bits - 1));
        let high = (1i64 << (cfg.coord_bits - 1)) - 1;
        if query
            .iter()
            .chain(vectors.iter().flatten())
            .any(|&value| value < low || value > high)
        {
            return Err(format!(
                "quantized projected coordinates must be in [{low},{high}]"
            ));
        }
    }
    let theta_plus_one = args
        .threshold
        .checked_add(1)
        .ok_or("threshold + 1 overflowed u128")?;
    if cfg.dist_bits < 128 && theta_plus_one >= (1u128 << cfg.dist_bits) {
        return Err(format!(
            "threshold+1={} does not fit DIST_BITS={}",
            theta_plus_one, cfg.dist_bits
        ));
    }

    let shape = ShapeBuilder::new(cfg).build(args.logical_n);
    let public = public_bits(&shape, query, theta_plus_one)?;

    let native_t = Instant::now();
    let (all_far, nearest_i, nearest_dist) = native_check(&vectors, query, args.threshold);
    let native_sec = native_t.elapsed().as_secs_f64();

    let (proof, commitment, mut timings) = prove_with_public(&shape, &vectors, &public, quantized)?;
    timings.native_time_sec = native_sec;

    let verify_t = Instant::now();
    let verify_result = verify_with_public(&shape, &commitment, &proof, &public, quantized);
    timings.verifier_time_sec = verify_t.elapsed().as_secs_f64();
    let verify_error = verify_result.as_ref().err().cloned();
    let valid = verify_result.is_ok();

    let proof_bundle = R1csProofBundleLigerito { commitment, proof };
    let proof_bundle_bytes = proof_bundle.to_bytes().len();
    let public_payload_bytes = public.len().div_ceil(8);
    let proof_size_bytes = proof_bundle_bytes + public_payload_bytes;
    let padded_n = 1usize << shape.n_log;
    let prover_time = timings.prover_time_sec;
    let native_vps = if native_sec > 0.0 {
        args.logical_n as f64 / native_sec
    } else {
        0.0
    };
    let metrics = Metrics {
        method: "far_flo",
        backend: "Flock/Ligerito",
        logical_n: args.logical_n,
        padded_n,
        padding_instances: padded_n - args.logical_n,
        original_d: args.original_d,
        projected_dim: shape.config.dimension,
        original_coord_bits: args.original_coord_bits,
        projected_coord_bits: shape.config.coord_bits,
        diff_bits: shape.config.diff_bits,
        dist_bits: shape.config.dist_bits,
        radius_squared: args.radius_squared,
        projected_threshold: args.threshold,
        quantization_divisor: args.quantization_divisor,
        quantization_rounding: if quantized {
            "nearest_integer_half_away_from_zero"
        } else {
            "none"
        },
        base_r1cs_rows: shape.useful_bits,
        base_r1cs_cols: 1usize << shape.k_log,
        base_r1cs_padded_dim: 1usize << shape.k_log,
        witness_bits_per_instance: 1usize << shape.k_log,
        public_bits: shape.public_bits_len,
        public_region_words: shape.public_region_words,
        xor_gates: shape.stats.xor_gates,
        and_gates: shape.stats.and_gates,
        subtraction_ands: shape.stats.subtraction_ands,
        squaring_ands: shape.stats.squaring_ands,
        accumulation_ands: shape.stats.accumulation_ands,
        comparison_ands: shape.stats.comparison_ands,
        witness_gen_sec: timings.witness_gen_sec,
        core_prover_sec: timings.core_prover_sec,
        pcs_open_sec: timings.pcs_open_sec,
        prover_time_sec: timings.prover_time_sec,
        verifier_time_sec: timings.verifier_time_sec,
        native_time_sec: timings.native_time_sec,
        proof_size_bytes,
        proof_size_kb: proof_size_bytes as f64 / 1024.0,
        proof_bundle_bytes,
        public_payload_bytes,
        peak_ram_gib: peak_rss_gib(),
        peak_allocated_gib: peak_allocated_gib(),
        memory_metric: "getrusage peak RSS; allocator peak reported separately",
        vectors_per_second: args.logical_n as f64 / prover_time.max(f64::MIN_POSITIVE),
        coordinates_per_second: (args.logical_n * shape.config.dimension) as f64
            / prover_time.max(f64::MIN_POSITIVE),
        and_constraints_per_second: (shape.stats.and_gates * padded_n) as f64
            / prover_time.max(f64::MIN_POSITIVE),
        native_vectors_per_second: native_vps,
        prover_native_overhead: prover_time / native_sec.max(f64::MIN_POSITIVE),
        nearest_projected_index: nearest_i,
        nearest_projected_distance_squared: nearest_dist,
        all_projected_distances_far: all_far,
        public_binding_included: true,
        proof_valid: valid && all_far,
        verify_error,
    };
    if let Some(parent) = args.json_out.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("create {}: {e}", parent.display()))?;
    }
    fs::write(
        &args.json_out,
        serde_json::to_string_pretty(&metrics).unwrap() + "\n",
    )
    .map_err(|e| format!("write {}: {e}", args.json_out.display()))?;
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small_shape() -> CircuitShape {
        let cfg = CircuitConfig {
            dimension: 2,
            coord_bits: 4,
            diff_bits: 5,
            square_bits: 5,
            dist_bits: 12,
        };
        ShapeBuilder::new(cfg).build(8)
    }

    fn final_borrow_for(shape: &CircuitShape, s: &[i64], q: &[i64], theta: u128) -> bool {
        let public = public_bits(shape, q, theta + 1).unwrap();
        let z = build_block_bool_witness(shape, &public, s).unwrap();
        z[shape.final_borrow_slot]
    }

    #[test]
    fn signed_encoding_bounds() {
        assert_eq!(
            encode_signed_bits(0, 4).unwrap(),
            vec![false, false, false, false]
        );
        assert_eq!(
            encode_signed_bits(-1, 4).unwrap(),
            vec![true, true, true, true]
        );
        assert!(encode_signed_bits(8, 4).is_err());
        assert!(encode_signed_bits(-9, 4).is_err());
    }

    #[test]
    fn comparator_boundary_matches_native() {
        let shape = small_shape();
        let q = [0, 0];
        let s = [3, 4];
        assert_eq!(final_borrow_for(&shape, &s, &q, 24), false);
        assert_eq!(final_borrow_for(&shape, &s, &q, 25), true);
        assert_eq!(final_borrow_for(&shape, &s, &q, 26), true);
    }

    #[test]
    fn quantized_m32_widths_are_exact() {
        let cfg = derive_widths(128, 8, 32, 8);
        assert_eq!(cfg.dimension, 32);
        assert_eq!(cfg.coord_bits, 8);
        assert_eq!(cfg.diff_bits, 9);
        assert_eq!(cfg.square_bits, 8);
        assert_eq!(cfg.dist_bits, 21);
        assert!(32u128 * 255 * 255 < (1u128 << cfg.dist_bits));
    }

    #[test]
    fn signed_subtraction_square_and_sum_match_native() {
        let shape = small_shape();
        let q = [-2, 3];
        for x0 in -8..8 {
            for x1 in -8..8 {
                let s = [x0, x1];
                let dist = (x0 as i128 + 2).pow(2) + (x1 as i128 - 3).pow(2);
                if dist > 0 {
                    assert_eq!(final_borrow_for(&shape, &s, &q, (dist - 1) as u128), false);
                }
                assert_eq!(final_borrow_for(&shape, &s, &q, dist as u128), true);
            }
        }
    }

    #[test]
    fn public_region_has_expected_shape() {
        let shape = small_shape();
        assert_eq!(shape.const_pos, 0);
        assert!(shape.public_region_words.is_power_of_two());
        assert!(shape.final_borrow_slot < shape.public_bits_len);
        let public = public_bits(&shape, &[1, -1], 7).unwrap();
        assert_eq!(public.len(), shape.public_region_words * 128);
        assert!(public[shape.const_pos]);
        assert!(!public[shape.final_borrow_slot]);
    }

    #[test]
    fn eq_table_uses_flock_little_endian_index_order() {
        let r0 = F128 { lo: 3, hi: 5 };
        let r1 = F128 { lo: 7, hi: 11 };
        let got = build_eq_table(&[r0, r1]);
        assert_eq!(got[0], (F128::ONE + r0) * (F128::ONE + r1));
        assert_eq!(got[1], r0 * (F128::ONE + r1));
        assert_eq!(got[2], (F128::ONE + r0) * r1);
        assert_eq!(got[3], r0 * r1);
    }

    #[test]
    #[ignore = "runs a real Ligerito proof; use for release smoke testing"]
    fn e2e_small_proof_roundtrip_and_public_tamper() {
        let probe = small_shape();
        let target_total_m = 22usize;
        assert!(probe.k_log < target_total_m);
        let logical_n = 1usize << (target_total_m - probe.k_log);
        let shape = ShapeBuilder::new(probe.config.clone()).build(logical_n);
        assert_eq!(shape.r1cs.m, target_total_m);

        let query = [0, 0];
        let vectors = vec![vec![3, 4]; logical_n];
        let threshold = 24u128;
        let public = public_bits(&shape, &query, threshold + 1).unwrap();
        let (proof, commitment, _) = prove_with_public(&shape, &vectors, &public, false).unwrap();
        verify_with_public(&shape, &commitment, &proof, &public, false).unwrap();

        let bad_public = public_bits(&shape, &query, threshold + 2).unwrap();
        assert!(verify_with_public(&shape, &commitment, &proof, &bad_public, false).is_err());
    }

    #[test]
    #[ignore = "runs a real quantized-domain Ligerito proof; use for release smoke testing"]
    fn e2e_quantized_boundary_and_public_tamper() {
        let cfg = CircuitConfig {
            dimension: 2,
            coord_bits: 4,
            diff_bits: 5,
            square_bits: 4,
            dist_bits: 9,
        };
        let probe = ShapeBuilder::new(cfg).build(8);
        let target_total_m = 22usize;
        let logical_n = 1usize << (target_total_m - probe.k_log);
        let shape = ShapeBuilder::new(probe.config.clone()).build(logical_n);

        let query = [0, 0];
        let vectors = vec![vec![2, 2]; logical_n];
        let threshold = 7u128;
        assert_eq!(native_check(&vectors, &query, threshold), (true, 0, 8));
        let public = public_bits(&shape, &query, threshold + 1).unwrap();
        let (proof, commitment, _) = prove_with_public(&shape, &vectors, &public, true).unwrap();
        verify_with_public(&shape, &commitment, &proof, &public, true).unwrap();

        let bad_public = public_bits(&shape, &query, threshold + 2).unwrap();
        assert!(verify_with_public(&shape, &commitment, &proof, &bad_public, true).is_err());
    }
}
