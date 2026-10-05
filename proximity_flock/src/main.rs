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
use flock_prover::r1cs_hashes::sha2;
use flock_prover::verifier;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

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
    dist_bits: usize,
}

#[derive(Clone, Debug)]
struct CircuitShape {
    config: CircuitConfig,
    r1cs: BlockR1cs,
    pcs_params: PcsParams,
    a_rows: Vec<Vec<usize>>,
    b_rows: Vec<Vec<usize>>,
    eval_order: Vec<Action>,
    root_bits: Vec<usize>,
    index_ok_slot: usize,
    index_bits: Vec<usize>,
    sibling_bits: Vec<Vec<usize>>,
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
    eval_order: Vec<Action>,
    root_bits: Vec<usize>,
    index_ok_slot: usize,
    index_bits: Vec<usize>,
    sibling_bits: Vec<Vec<usize>>,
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

fn derive_widths(dimension: usize, coord_bits: usize) -> CircuitConfig {
    assert!(dimension > 0);
    assert!(coord_bits > 1 && coord_bits < 63);
    let diff_bits = coord_bits + 1;
    let max_delta = (1u128 << coord_bits) - 1;
    let max_distance = dimension as u128 * max_delta * max_delta;
    let dist_bits = (u128::BITS - max_distance.leading_zeros()) as usize;
    CircuitConfig {
        dimension,
        coord_bits,
        diff_bits,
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
            root_bits: Vec::new(),
            index_ok_slot: 0,
            index_bits: Vec::new(),
            sibling_bits: Vec::new(),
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
            "slot {slot} row set twice in exact_flock circuit"
        );
        self.a_rows[slot] = a;
        self.b_rows[slot] = b;
        self.row_set[slot] = true;
        self.eval_order.push(Action::Gate(slot));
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
        // The generic signed-difference representation has one unreachable
        // magnitude (2^coord_bits). Exact-Flock derives `width` from the true
        // input-domain bound (2^coord_bits - 1), so static carry expressions
        // above `width` may exist even though every valid signed-coordinate
        // witness evaluates them to zero. Lower distance bits are unaffected.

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
        self.index_ok_slot = self.alloc();
        for _ in 0..256 {
            let s = self.alloc();
            self.root_bits.push(s);
        }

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

            for u in 0..self.cfg.diff_bits {
                weighted_cols[2 * u].push(abs[u].clone());
                for v in (u + 1)..self.cfg.diff_bits {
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

        self.membership();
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
            root_bits: self.root_bits,
            index_ok_slot: self.index_ok_slot,
            index_bits: self.index_bits,
            sibling_bits: self.sibling_bits,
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
    root: &[u8],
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
    bits[shape.final_borrow_slot] = true;
    bits[shape.index_ok_slot] = true;
    for i in 0..256 {
        bits[shape.root_bits[i]] = (root[i / 8] >> (i % 8)) & 1 == 1;
    }
    Ok(bits)
}

fn build_block_bool_witness(
    shape: &CircuitShape,
    public: &[bool],
    witness: &MemberWitness,
) -> Result<Vec<bool>, String> {
    let vector = &witness.vector;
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
    for (i, &slot) in shape.index_bits.iter().enumerate() {
        z[slot] = (witness.index >> i) & 1 == 1;
    }
    for level in 0..17 {
        for bit in 0..256 {
            z[shape.sibling_bits[level][bit]] =
                (witness.siblings[level][bit / 8] >> (bit % 8)) & 1 == 1;
        }
    }
    for action in &shape.eval_order {
        match action {
            Action::Gate(row) => {
                z[*row] = eval_expr(&z, &shape.a_rows[*row]) & eval_expr(&z, &shape.b_rows[*row]);
            }
            Action::Sha { offset, h, m } => {
                let mut hh = [0u32; 8];
                let mut mm = [0u32; 16];
                for i in 0..256 {
                    if eval_expr(&z, &h[i]) {
                        hh[i / 32] |= 1 << (i % 32);
                    }
                }
                for i in 0..512 {
                    if eval_expr(&z, &m[i]) {
                        mm[i / 32] |= 1 << (i % 32);
                    }
                }
                let block = sha2::build_block_witness(&hh, &mm);
                z[*offset..*offset + sha2::K].copy_from_slice(&block);
            }
        }
    }
    Ok(z)
}

fn write_block_ab(
    shape: &CircuitShape,
    public: &[bool],
    witness: &MemberWitness,
    z_words: &mut [u64],
    a_words: &mut [u64],
    b_words: &mut [u64],
) -> Result<(), String> {
    let z = build_block_bool_witness(shape, public, witness)?;
    for row in 0..shape.useful_bits {
        set_bit(z_words, row, z[row]);
        set_bit(a_words, row, eval_expr(&z, &shape.a_rows[row]));
        set_bit(b_words, row, eval_expr(&z, &shape.b_rows[row]));
    }
    Ok(())
}

fn generate_witness_ab(
    shape: &CircuitShape,
    vectors: &[MemberWitness],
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
        return Err("empty database".to_string());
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
    vectors: &[MemberWitness],
    public: &[bool],
) -> Result<(R1csProofLigerito, pcs::Commitment, Timings), String> {
    let mut timings = Timings::default();
    let t = Instant::now();
    let (z, a, b, z_lc) = generate_witness_ab(shape, vectors, public)?;
    timings.witness_gen_sec = t.elapsed().as_secs_f64();

    let mut challenger = FsChallenger::new(b"proximity-flock-v1");
    challenger.observe_bytes(&public.iter().map(|b| *b as u8).collect::<Vec<_>>());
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
) -> Result<(), String> {
    let mut challenger = FsChallenger::new(b"proximity-flock-v1");
    challenger.observe_bytes(&public.iter().map(|b| *b as u8).collect::<Vec<_>>());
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

#[derive(Clone, Debug)]
enum Action {
    Gate(usize),
    Sha {
        offset: usize,
        h: Vec<Expr>,
        m: Vec<Expr>,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
struct MemberWitness {
    vector: Vec<i64>,
    index: usize,
    siblings: Vec<Vec<u8>>,
}

impl ShapeBuilder {
    fn byte_const(&self, x: u8) -> Vec<Expr> {
        (0..8)
            .map(|i| {
                if x >> i & 1 == 1 {
                    self.one()
                } else {
                    self.zero()
                }
            })
            .collect()
    }
    fn sha_compress(&mut self, h: Vec<Expr>, m: Vec<Expr>) -> Vec<Expr> {
        let off = self.next;
        self.alloc_until(off + sha2::K);
        let (a, b) = sha2::build_matrices();
        for i in 0..sha2::K {
            self.a_rows[off + i] = a.rows[i].iter().map(|j| off + j).collect();
            self.b_rows[off + i] = b.rows[i].iter().map(|j| off + j).collect();
            self.row_set[off + i] = true;
        }
        for i in 0..256 {
            let s = off + sha2::h_bit(i / 32, i % 32);
            self.a_rows[s] = h[i].clone();
            self.b_rows[s] = self.one();
        }
        for i in 0..512 {
            let s = off + sha2::m_bit(i / 32, i % 32);
            self.a_rows[s] = m[i].clone();
            self.b_rows[s] = self.one();
        }
        self.a_rows[off + sha2::Z_CONST_POS] = self.one();
        self.b_rows[off + sha2::Z_CONST_POS] = self.one();
        self.eval_order.push(Action::Sha { offset: off, h, m });
        (0..256)
            .map(|i| vec![off + sha2::h_out_bit(i / 32, i % 32)])
            .collect()
    }
    // Input/output bytes use canonical SHA-256 order; each byte is LSB-first internally.
    fn hash(&mut self, mut bytes: Vec<Vec<Expr>>) -> Vec<Expr> {
        let bit_len = (bytes.len() as u64) * 8;
        bytes.push(self.byte_const(128));
        while bytes.len() % 64 != 56 {
            bytes.push(self.byte_const(0));
        }
        for b in bit_len.to_be_bytes() {
            bytes.push(self.byte_const(b));
        }
        let mut h = (0..256)
            .map(|i| {
                if sha2::SHA256_IV[i / 32] >> (i % 32) & 1 == 1 {
                    self.one()
                } else {
                    self.zero()
                }
            })
            .collect::<Vec<_>>();
        for block in bytes.chunks(64) {
            let m = (0..512)
                .map(|i| block[(i / 32) * 4 + 3 - (i % 32) / 8][i % 8].clone())
                .collect();
            h = self.sha_compress(h, m);
        }
        (0..256)
            .map(|i| h[(i / 32) * 32 + (3 - (i % 32) / 8) * 8 + i % 8].clone())
            .collect()
    }
    fn membership(&mut self) {
        let mut bytes = vec![self.byte_const(0)];
        for row in self.private_bits.clone() {
            let mut b = row.into_iter().map(|s| vec![s]).collect::<Vec<_>>();
            b[7] = xor_exprs(&[&b[7], &self.one()]); // centered int8 -> unsigned byte
            bytes.push(b);
        }
        let mut current = self.hash(bytes);
        for _ in 0..17 {
            let b = self.input_slot();
            self.index_bits.push(b);
        }
        // Index < 100000, using the same borrow recurrence as the distance comparator.
        let mut borrow = self.zero();
        for i in 0..17 {
            let d = vec![self.index_bits[i]];
            let y = if (100000usize >> i) & 1 == 1 {
                self.one()
            } else {
                self.zero()
            };
            let p = self.product(
                xor_exprs(&[&d, &y]),
                xor_exprs(&[&d, &borrow]),
                GateBucket::Other,
            );
            let next = xor_exprs(&[&p, &d, &y, &borrow]);
            if i == 16 {
                self.lin_into(self.index_ok_slot, next);
            } else {
                borrow = self.lin(next);
            }
        }
        for level in 0..17 {
            let sib = (0..256).map(|_| self.input_slot()).collect::<Vec<_>>();
            self.sibling_bits.push(sib.clone());
            let dir = vec![self.index_bits[level]];
            let mut left = Vec::new();
            let mut right = Vec::new();
            for i in 0..256 {
                let s = vec![sib[i]];
                let t = self.product(
                    dir.clone(),
                    xor_exprs(&[&current[i], &s]),
                    GateBucket::Other,
                );
                left.push(self.lin(xor_exprs(&[&current[i], &t])));
                right.push(self.lin(xor_exprs(&[&s, &t])));
            }
            let mut bytes = vec![self.byte_const(1)];
            bytes.extend(left.chunks(8).map(|s| s.to_vec()));
            bytes.extend(right.chunks(8).map(|s| s.to_vec()));
            current = self.hash(bytes);
        }
        for i in 0..256 {
            self.lin_into(self.root_bits[i], current[i].clone());
        }
    }
}
#[derive(Serialize, Deserialize)]
struct PublicStatement {
    root: Vec<u8>,
    query: Vec<i64>,
    radius: u128,
    n: usize,
    version: String,
}
fn hash_bytes(data: &[u8]) -> Vec<u8> {
    let mut m = data.to_vec();
    let len = (m.len() as u64) * 8;
    m.push(0x80);
    while m.len() % 64 != 56 {
        m.push(0);
    }
    m.extend(len.to_be_bytes());
    let mut h = sha2::SHA256_IV;
    for b in m.chunks(64) {
        let mut w = [0u32; 16];
        for i in 0..16 {
            w[i] = u32::from_be_bytes(b[4 * i..4 * i + 4].try_into().unwrap());
        }
        h = sha2::sha256_compress(&h, &w);
    }
    h.iter().flat_map(|v| v.to_be_bytes()).collect()
}
fn leaf(v: &[i64]) -> Vec<u8> {
    let mut b = vec![0];
    b.extend(v.iter().map(|v| (v + 128) as u8));
    hash_bytes(&b)
}
fn parent(a: &[u8], b: &[u8]) -> Vec<u8> {
    let mut x = vec![1];
    x.extend(a);
    x.extend(b);
    hash_bytes(&x)
}
fn read_vectors(path: &Path) -> Result<Vec<Vec<i64>>, String> {
    fs::read_to_string(path)
        .map_err(|e| e.to_string())?
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            l.split_whitespace()
                .map(|x| x.parse::<i64>().map_err(|e| e.to_string()))
                .collect()
        })
        .collect()
}
fn artifact() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("artifacts")
}
fn setup() -> Result<(), String> {
    let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../data/sift_100k_1k");
    let db = read_vectors(&data.join("database_centered.txt"))?;
    let qs = read_vectors(&data.join("queries_centered.txt"))?;
    assert_eq!(db.len(), 100000);
    for v in db.iter().chain(qs.iter()) {
        assert_eq!(v.len(), 128);
        assert!(v.iter().all(|x| (-128..=127).contains(x)));
    }
    let t = Instant::now();
    let (index, distance) = db
        .iter()
        .enumerate()
        .map(|(i, v)| {
            (
                i,
                v.iter()
                    .zip(&qs[0])
                    .map(|(a, b)| (a - b) * (a - b))
                    .sum::<i64>(),
            )
        })
        .min_by_key(|x| x.1)
        .unwrap();
    let search = t.elapsed().as_secs_f64();
    assert!(distance <= 49460);
    let t = Instant::now();
    let mut levels = vec![
        (0..131072)
            .into_par_iter()
            .map(|i| {
                if i < db.len() {
                    leaf(&db[i])
                } else {
                    let mut b = vec![2];
                    b.extend((i as u32).to_le_bytes());
                    hash_bytes(&b)
                }
            })
            .collect::<Vec<_>>(),
    ];
    while levels.last().unwrap().len() > 1 {
        let prev = levels.last().unwrap();
        levels.push(prev.par_chunks(2).map(|p| parent(&p[0], &p[1])).collect());
    }
    let setup_sec = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let mut pos = index;
    let siblings = levels
        .iter()
        .take(17)
        .map(|l| {
            let s = l[pos ^ 1].clone();
            pos >>= 1;
            s
        })
        .collect();
    let w = MemberWitness {
        vector: db[index].clone(),
        index,
        siblings,
    };
    let witness_sec = t.elapsed().as_secs_f64();
    let statement = PublicStatement {
        root: levels[17][0].clone(),
        query: qs[0].clone(),
        radius: 49460,
        n: 100000,
        version: "proximity-flock-v1".into(),
    };
    fs::create_dir_all(artifact()).unwrap();
    fs::write(
        artifact().join("snapshot.json"),
        serde_json::to_vec_pretty(&statement).unwrap(),
    )
    .unwrap();
    fs::write(
        artifact().join("private_witness.json"),
        serde_json::to_vec(&w).unwrap(),
    )
    .unwrap();
    fs::write(
        artifact().join("tree.bin"),
        bincode::serialize(&levels).unwrap(),
    )
    .unwrap();
    let m = serde_json::json!({"database_preprocessing_sec":setup_sec,"search_sec":search,"membership_witness_sec":witness_sec,"query_index":0,"source_query_index":3,"selected_index":index,"distance_squared":distance,"peak_ram_gib":peak_rss_gib()});
    fs::write(
        artifact().join("setup.json"),
        serde_json::to_vec_pretty(&m).unwrap(),
    )
    .unwrap();
    println!("{m}");
    Ok(())
}
fn check_constraints(shape: &CircuitShape, z: &[bool], public: &[bool]) -> bool {
    z[..public.len()] == *public
        && (0..(1 << shape.k_log))
            .all(|r| eval_expr(z, &shape.a_rows[r]) & eval_expr(z, &shape.b_rows[r]) == z[r])
}
fn run() -> Result<(), String> {
    let _ = flock_prover::init_perf_thread_pool();
    let command = std::env::args().nth(1).unwrap_or("bench".into());
    if command == "setup" {
        return setup();
    }
    let snapshot_path = std::env::args()
        .nth(2)
        .map(PathBuf::from)
        .unwrap_or(artifact().join("snapshot.json"));
    let st: PublicStatement =
        serde_json::from_slice(&fs::read(snapshot_path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    if st.n != 100000
        || st.version != "proximity-flock-v1"
        || st.root.len() != 32
        || st.query.len() != 128
        || st.radius > 8_323_200
    {
        return Err("invalid public statement".into());
    }
    let t = Instant::now();
    let shape = ShapeBuilder::new(derive_widths(128, 8)).build(1);
    let circuit_setup = t.elapsed().as_secs_f64();
    let public = public_bits(&shape, &st.query, st.radius + 1, &st.root)?;
    if command == "verify" {
        let bytes = fs::read(artifact().join("proof.bin")).map_err(|e| e.to_string())?;
        let bundle = R1csProofBundleLigerito::from_bytes(&bytes).map_err(|e| format!("{e:?}"))?;
        let t = Instant::now();
        verify_with_public(&shape, &bundle.commitment, &bundle.proof, &public)?;
        let m = serde_json::json!({"valid":true,"verifier_time_sec":t.elapsed().as_secs_f64(),"peak_ram_gib":peak_rss_gib(),"circuit_setup_sec":circuit_setup});
        fs::write(
            artifact().join("verify.json"),
            serde_json::to_vec_pretty(&m).unwrap(),
        )
        .unwrap();
        println!("{m}");
        return Ok(());
    }
    let w: MemberWitness = serde_json::from_slice(
        &fs::read(artifact().join("private_witness.json")).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    if command == "test" {
        let z = build_block_bool_witness(&shape, &public, &w)?;
        assert!(check_constraints(&shape, &z, &public));
        let mut bad = w.clone();
        bad.vector[0] = if bad.vector[0] == 127 {
            126
        } else {
            bad.vector[0] + 1
        };
        assert!(!check_constraints(
            &shape,
            &build_block_bool_witness(&shape, &public, &bad)?,
            &public
        ));
        bad = w.clone();
        bad.siblings[0][0] ^= 1;
        assert!(!check_constraints(
            &shape,
            &build_block_bool_witness(&shape, &public, &bad)?,
            &public
        ));
        bad = w.clone();
        bad.index = 100000;
        assert!(!check_constraints(
            &shape,
            &build_block_bool_witness(&shape, &public, &bad)?,
            &public
        ));
        let dist = w
            .vector
            .iter()
            .zip(&st.query)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<i64>() as u128;
        let eq = public_bits(&shape, &st.query, dist + 1, &st.root)?;
        assert!(check_constraints(
            &shape,
            &build_block_bool_witness(&shape, &eq, &w)?,
            &eq
        ));
        let fail = public_bits(&shape, &st.query, dist, &st.root)?;
        assert!(!check_constraints(
            &shape,
            &build_block_bool_witness(&shape, &fail, &w)?,
            &fail
        ));
        // Synthetic trees exercise the signed-coordinate extremes and distance zero.
        for (vector, query, squared_radius) in [
            (vec![-128; 128], vec![127; 128], 8_323_200u128),
            (vec![127; 128], vec![127; 128], 0u128),
        ] {
            let mut synthetic = w.clone();
            synthetic.vector = vector;
            let mut root = leaf(&synthetic.vector);
            for (level, sibling) in synthetic.siblings.iter().enumerate() {
                root = if synthetic.index >> level & 1 == 0 {
                    parent(&root, sibling)
                } else {
                    parent(sibling, &root)
                };
            }
            let bits = public_bits(&shape, &query, squared_radius + 1, &root)?;
            assert!(check_constraints(
                &shape,
                &build_block_bool_witness(&shape, &bits, &synthetic)?,
                &bits
            ));
        }
        println!(
            "native/circuit SHA-256, complete path, row binding, padding-index rejection, inclusive boundary, signed extremes, zero distance: passed"
        );
        return Ok(());
    }
    let explicit_preprocessing = command == "bench-preprocessed";
    if command != "bench" && command != "prove" && !explicit_preprocessing {
        return Err("expected setup/prove/verify/bench/bench-preprocessed/test".into());
    }
    // This digest depends only on the fixed circuit. Charge its lazy first-use
    // computation to reusable preprocessing, before any query proof is timed.
    let digest_setup = if explicit_preprocessing {
        let t = Instant::now();
        let _ = shape.r1cs.statement_digest();
        t.elapsed().as_secs_f64()
    } else {
        0.0
    };
    let rounds = if explicit_preprocessing {
        5
    } else if command == "bench" {
        6
    } else {
        1
    };
    let mut samples = Vec::new();
    for i in 0..rounds {
        let total = Instant::now();
        let (proof, commitment, mut timing) = prove_with_public(&shape, &[w.clone()], &public)?;
        timing.prover_time_sec = total.elapsed().as_secs_f64();
        let t = Instant::now();
        verify_with_public(&shape, &commitment, &proof, &public)?;
        timing.verifier_time_sec = t.elapsed().as_secs_f64();
        if i == 0 {
            let mut bad = public.clone();
            bad[shape.root_bits[0]] ^= true;
            assert!(verify_with_public(&shape, &commitment, &proof, &bad).is_err());
            let mut bad = public.clone();
            bad[shape.query_bits[0][0]] ^= true;
            assert!(verify_with_public(&shape, &commitment, &proof, &bad).is_err());
            let mut bad = public.clone();
            bad[shape.theta_bits[0]] ^= true;
            assert!(verify_with_public(&shape, &commitment, &proof, &bad).is_err());
            let mut c = commitment.clone();
            c.root[0] ^= 1;
            assert!(verify_with_public(&shape, &c, &proof, &public).is_err());
            assert!(R1csProofBundleLigerito::from_bytes(b"malformed").is_err());
        }
        let t = Instant::now();
        let bytes = R1csProofBundleLigerito { commitment, proof }.to_bytes();
        let serialization = t.elapsed().as_secs_f64();
        let proof_name = if explicit_preprocessing {
            "preprocessed_proof.bin"
        } else {
            "proof.bin"
        };
        fs::write(artifact().join(proof_name), &bytes).unwrap();
        let m = serde_json::json!({"run":i,"warmup":command=="bench"&&i==0,"timings":timing,"proof_size_bytes":bytes.len(),"serialization_sec":serialization,"peak_ram_gib":peak_rss_gib(),"peak_allocated_gib":peak_allocated_gib()});
        println!("{m}");
        samples.push(m);
    }
    let m = serde_json::json!({"method":"proximity_flock","zero_knowledge":false,"profile":"Fast","target_security_bits":100,"database_rows":100000,"depth":17,"logical_instances":1,"padded_instances":1usize<<shape.n_log,"circuit_rows":shape.useful_bits,"padded_circuit_rows":1usize<<shape.k_log,"circuit_setup_sec":circuit_setup,"digest_setup_sec":digest_setup,"circuit_preprocessing_sec":circuit_setup+digest_setup,"explicit_preprocessing":explicit_preprocessing,"threads":rayon::current_num_threads(),"samples":samples});
    fs::write(
        artifact().join(if explicit_preprocessing {
            "preprocessed_metrics.json"
        } else {
            "metrics.json"
        }),
        serde_json::to_vec_pretty(&m).unwrap(),
    )
    .unwrap();
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
