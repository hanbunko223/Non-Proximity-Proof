// Included in the isolated original circuit module so the private circuit and
// proof functions can be reused without changing the original implementation.
use std::io::{BufRead, Read, Write};

// Keep one large and one small reusable scratch buffer (3 GiB at m=33).
// The upstream all-phase warmup reserves 21 GiB per process at this shape;
// it also retains new witness buffers between requests. Bound retention here,
// using the existing public pool API and leaving proof algorithms unchanged.
fn retain_scratch(m: usize, prewarm: bool) {
    let mut buffers = [
        flock_prover::scratch::take_f128(1usize << (m - 6)),
        flock_prover::scratch::take_f128(1usize << (m - 7)),
    ];
    flock_prover::scratch::clear();
    if prewarm {
        buffers.par_iter_mut().for_each(|buffer| {
            buffer.par_chunks_mut(1 << 16).for_each(|chunk| chunk.fill(F128::ZERO));
        });
    }
    for buffer in buffers {
        flock_prover::scratch::give_f128(buffer);
    }
}

// Return dead scratch allocations to the OS. Cleanup is completed before
// responding, so it remains inside query timing.
fn release_unused_heap() {
    #[cfg(target_os = "macos")]
    unsafe {
        unsafe extern "C" {
            fn malloc_zone_pressure_relief(zone: *mut libc::c_void, goal: usize) -> usize;
        }
        malloc_zone_pressure_relief(std::ptr::null_mut(), 0);
    }
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    op: String,
    query: Vec<i64>,
    proof: PathBuf,
    radius_squared: u128,
}

struct PreparedExact {
    shape: CircuitShape,
    vectors: Option<Vec<Vec<i64>>>,
    prover_config: flock_prover::pcs::ligerito::ProverConfig,
    verifier_config: flock_prover::pcs::ligerito::VerifierConfig,
}

fn load_binary_database(path: &Path, rows: usize) -> Result<Vec<Vec<i64>>, String> {
    let bytes = fs::read(path).map_err(|e| format!("read database: {e}"))?;
    if bytes.len() != rows * 128 * 2 {
        return Err("database byte count mismatch".into());
    }
    bytes.chunks_exact(256).map(|row| {
        row.chunks_exact(2).map(|word| {
            let value = i16::from_le_bytes([word[0], word[1]]) as i64;
            if !(-128..=127).contains(&value) {
                Err("database coordinate outside signed-int8 range".into())
            } else {
                Ok(value)
            }
        }).collect()
    }).collect()
}

impl PreparedExact {
    fn handle(&self, req: Request) -> Result<serde_json::Value, String> {
        if req.query.len() != 128 || req.query.iter().any(|x| !(-128..=127).contains(x)) {
            return Err("invalid query dimensions or coordinates".into());
        }
        if req.radius_squared != 49_460 {
            return Err("radius differs from fixed public statement".into());
        }
        let public = public_bits(&self.shape, &req.query, req.radius_squared + 1)?;
        match req.op.as_str() {
            "prove" => {
                let vectors = self.vectors.as_ref().ok_or("not a prover service")?;
                let tick = Instant::now();
                let (far, nearest_index, nearest_squared) = native_check(vectors, &req.query, req.radius_squared);
                let scan_seconds = tick.elapsed().as_secs_f64();
                if !far {
                    // Invalidate an old proof at this requested output path.
                    if let Some(parent) = req.proof.parent() {
                        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
                    }
                    fs::write(&req.proof, b"NOT_PROVEN_FAR\n").map_err(|e| e.to_string())?;
                    return Ok(serde_json::json!({"accepted":false,"native_scan_seconds":scan_seconds,
                        "nearest_index":nearest_index,"nearest_distance_squared":nearest_squared}));
                }
                let (proof, commitment, stages) = prove_with_public_prepared(
                    &self.shape, vectors, &public, &self.prover_config)?;
                let bytes = R1csProofBundleLigerito { commitment, proof }.to_bytes();
                if let Some(parent) = req.proof.parent() {
                    fs::create_dir_all(parent).map_err(|e| e.to_string())?;
                }
                fs::write(&req.proof, &bytes).map_err(|e| e.to_string())?;
                Ok(serde_json::json!({"accepted":true,"native_scan_seconds":scan_seconds,
                    "nearest_index":nearest_index,"nearest_distance_squared":nearest_squared,
                    "stages":stages}))
            }
            "verify" => {
                if self.vectors.is_some() {return Err("not a verifier service".into());}
                let size = fs::metadata(&req.proof).map_err(|e| e.to_string())?.len();
                if size > 64 * 1024 * 1024 {return Err("oversized exact proof".into());}
                let bytes = fs::read(&req.proof).map_err(|e| e.to_string())?;
                let bundle = R1csProofBundleLigerito::from_bytes(&bytes).map_err(|e| e.to_string())?;
                verify_with_public_prepared(&self.shape, &bundle.commitment, &bundle.proof,
                    &public, &self.verifier_config)?;
                Ok(serde_json::json!({"valid":true}))
            }
            _ => Err("unknown operation".into()),
        }
    }
}

pub fn serve() -> Result<(), String> {
    let started = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut mode = "prover".to_string();
    let mut database = PathBuf::new();
    let mut rows = 100_000usize;
    if args.len() % 2 != 0 {return Err("arguments require key/value pairs".into());}
    for pair in args.chunks_exact(2) {
        match pair[0].as_str() {
            "--mode" => mode = pair[1].clone(),
            "--database" => database = PathBuf::from(&pair[1]),
            "--logical-n" => rows = pair[1].parse().map_err(|_| "invalid row count")?,
            _ => return Err(format!("unknown argument {}", pair[0])),
        }
    }
    if (mode != "prover" && mode != "verifier") || rows < 1 || rows > 100_000 {
        return Err("invalid mode or row count".into());
    }
    let _ = flock_prover::init_perf_thread_pool();
    let vectors = if mode == "prover" {Some(load_binary_database(&database, rows)?)} else {None};
    let shape = ShapeBuilder::new(derive_widths(128, 8)).build(rows);
    // Explicitly complete lazy, query-independent construction before ready.
    let _ = shape.r1cs.statement_digest();
    let _ = shape.r1cs.csc_lincheck_circuit();
    let prover_config = shape.pcs_params.ligerito_prover_config()?;
    let verifier_config = shape.pcs_params.ligerito_verifier_config()?;
    let service = PreparedExact { shape, vectors, prover_config, verifier_config };
    if mode == "prover" {retain_scratch(service.shape.r1cs.m, true);}
    release_unused_heap();
    let stdout = std::io::stdout();
    let mut output = stdout.lock();
    writeln!(output, "{}", serde_json::json!({"ready":true,"mode":mode,"database_rows":rows,
        "workers":rayon::current_num_threads(),"initialization_seconds":started.elapsed().as_secs_f64(),
        "prior_database_commitment_binding":false})).map_err(|e| e.to_string())?;
    output.flush().map_err(|e| e.to_string())?;
    let stdin = std::io::stdin();
    let mut input = stdin.lock();
    loop {
        let mut raw = Vec::new();
        let read = (&mut input).take(1 << 20).read_until(b'\n', &mut raw).map_err(|e| e.to_string())?;
        if read == 0 {break;}
        if raw.last() != Some(&b'\n') {return Err("oversized or unterminated request".into());}
        let tick = Instant::now();
        let result = serde_json::from_slice::<Request>(&raw).map_err(|e| e.to_string()).and_then(|req| service.handle(req));
        if mode == "prover" {retain_scratch(service.shape.r1cs.m, false);}
        else {flock_prover::scratch::clear();}
        release_unused_heap();
        let mut response = match result {
            Ok(value) => value,
            Err(error) => serde_json::json!({"ok":false,"error":error}),
        };
        if response.get("ok").is_none() {response["ok"] = true.into();}
        response["live_allocation_bytes"] = CUR.load(Ordering::Relaxed).into();
        response["response_seconds"] = tick.elapsed().as_secs_f64().into();
        writeln!(output, "{response}").map_err(|e| e.to_string())?;
        output.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}
