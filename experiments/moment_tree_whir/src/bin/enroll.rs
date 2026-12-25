//! Offline, trusted Moment Tree enrollment. Only the blinded key is public.
#[path = "../basis.rs"]
mod basis;
#[allow(dead_code)]
#[path = "../index.rs"]
mod index;
#[allow(dead_code)]
#[path = "../transform.rs"]
mod transform;
use curve25519_dalek::{
    ristretto::{RistrettoBasepointTable, RistrettoPoint as P},
    scalar::Scalar,
    traits::Identity,
};
use index::*;
use rand::{RngExt, SeedableRng, rngs::StdRng};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::{fs, io::Read, path::Path, time::Instant};
type D = [u8; 32];
// Quadratic truncated-power sums. Add the mass at x after output x,
// then advance the two finite differences by one integer step.
fn sweep(hist: &[P], out: &mut [P], reverse: bool) {
    let (mut mass, mut first, mut second) = (P::identity(), P::identity(), P::identity());
    for j in 0..256 {
        let x = if reverse { 255 - j } else { j };
        out[x] += second;
        mass += hist[x];
        second += first + first + mass;
        first += mass;
    }
}
fn boxes(b: &[[u8; 256]], g: &[P], d: usize) -> Vec<P> {
    let mut low = vec![P::identity(); 256];
    let mut high = low.clone();
    let mut out = low.clone();
    for (x, base) in b.iter().zip(g) {
        low[x[d] as usize] += base;
        high[x[d + 128] as usize] += base;
    }
    sweep(&low, &mut out, true);
    sweep(&high, &mut out, false);
    out
}
fn main() {
    let dir = Path::new("private");
    let beginning = Instant::now();
    let db = original();
    let idx = Index::build(&db);
    let tree_s = beginning.elapsed().as_secs_f64();
    let clock = Instant::now();
    idx.audit(&db);
    idx.save(dir);
    let anchor = fs::read("../../private_registration/art/vk").unwrap();
    assert_eq!(
        hex(&Sha256::digest(&anchor)),
        env!("ANSWER_KEY_PIN")
    );
    let root: D = anchor[..32].try_into().unwrap();
    let audit_s = clock.elapsed().as_secs_f64();
    eprintln!("tree and audit {:.3}s", tree_s + audit_s);
    if std::env::args().nth(2).as_deref() == Some("tree-only") {
        return;
    }
    assert!(
        !dir.join("vk").exists() && !dir.join("blind").exists(),
        "preserve existing registration"
    );
    let clock = Instant::now();
    let transform_root = transform::setup(&idx, dir);
    let transform_s = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let gens = basis::generators();
    let h = RistrettoBasepointTable::create(&gens[WIDTH]);
    let mut seed = [0; 32];
    fs::File::open("/dev/urandom")
        .unwrap()
        .read_exact(&mut seed)
        .unwrap();
    let mut tape = StdRng::from_seed(seed);
    let mut blind = vec![[0; 32]; KEY_LEN];
    let mut key = blind.clone();
    let seeds: Vec<[u8; 32]> = (0..BOX_BLOCKS * 128).map(|_| tape.random()).collect();
    let tick = std::sync::atomic::AtomicUsize::new(0);
    key[..BOX_COLS]
        .par_chunks_mut(256)
        .zip(blind[..BOX_COLS].par_chunks_mut(256))
        .enumerate()
        .for_each(|(i, (pubs, privs))| {
            let mut rng = StdRng::from_seed(seeds[i]);
            let offset = i / 128 * WIDTH;
            let row = &idx.boxes[offset..offset + WIDTH];
            let out = boxes(row, &gens, i % 128);
            if i % 128 == 0 {
                // Independently evaluate each block at a reproducible test coordinate.
                let x = (i / 128 * 179 + 3) % 256;
                let direct: Vec<_> = row
                    .iter()
                    .map(|v| {
                        let z = x as u8;
                        (z.abs_diff(z.clamp(v[0], v[128])) as u32).pow(2)
                    })
                    .collect();
                assert_eq!(basis::small_sum(&direct, &gens[..WIDTH], 16), out[x]);
            }
            for ((p, b), u) in pubs.iter_mut().zip(privs).zip(out) {
                let r = Scalar::from_bytes_mod_order_wide(&rng.random());
                *p = (u + &h * &r).compress().to_bytes();
                *b = r.to_bytes();
            }
            let n = tick.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if n % 2048 == 0 {
                eprintln!(
                    "box columns {n}/32768 {:.2}s",
                    clock.elapsed().as_secs_f64()
                );
            }
        });
    let box_s = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let seeds: Vec<[u8; 32]> = (0..ROWS - BOX_BLOCKS).map(|_| tape.random()).collect();
    key[BOX_COLS..]
        .par_chunks_mut(129)
        .zip(blind[BOX_COLS..].par_chunks_mut(129))
        .enumerate()
        .for_each(|(i, (pubs, privs))| {
            let mut rng = StdRng::from_seed(seeds[i]);
            let data = &idx.ordered[i * WIDTH * 128..((i + 1) * WIDTH).min(N) * 128];
            for j in 0..129 {
                let col: Vec<_> = data
                    .chunks_exact(128)
                    .map(|row| {
                        if j == 128 {
                            row.iter().map(|&x| (x as u32).pow(2)).sum()
                        } else {
                            row[j] as u32
                        }
                    })
                    .collect();
                let r = Scalar::from_bytes_mod_order_wide(&rng.random());
                let u = basis::small_sum(&col, &gens[..col.len()], if j == 128 { 23 } else { 8 });
                pubs[j] = (u + &h * &r).compress().to_bytes();
                privs[j] = r.to_bytes();
            }
        });
    let point_s = clock.elapsed().as_secs_f64();
    let mut bytes = Vec::with_capacity(32 + KEY_LEN * 32);
    bytes.extend(root);
    bytes.extend(transform_root);
    bytes.extend_from_slice(key.as_flattened());
    fs::write(dir.join("blind"), blind.as_flattened()).unwrap();
    fs::write(dir.join("vk"), &bytes).unwrap();
    println!(
        "{}",
        serde_json::json!({"N":N,"box_slots":POINT,"leaves":N,"projection_root":hex(&transform_root),"transform_s":transform_s,"projection_bytes":transform::extent(),"box_blocks":BOX_BLOCKS,"tree_build_s":tree_s,"audit_and_save_s":audit_s,"box_commit_s":box_s,"point_commit_s":point_s,"setup_s":beginning.elapsed().as_secs_f64(),"index_bytes":POINT*256,"public_bytes":bytes.len(),"blind_bytes":blind.len()*32,"commitment":hex(&Sha256::digest(&bytes))})
    );
}
#[test]
fn all_grid_values() {
    let g = basis::generators();
    let b: Vec<[u8; 256]> = (0..31)
        .map(|i| {
            let mut a = [i * 6; 256];
            a[128..].fill(i * 6 + 57);
            a
        })
        .collect();
    for (x, p) in boxes(&b, &g, 1).iter().enumerate() {
        let c: Vec<u32> = b
            .iter()
            .map(|v| {
                let z = x as u8;
                (z.abs_diff(z.clamp(v[1], v[129])) as u32).pow(2)
            })
            .collect();
        assert_eq!(basis::small_sum(&c, &g[..31], 16), *p)
    }
}
