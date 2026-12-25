#![allow(unused, non_snake_case)]
pub mod brute_force;
pub mod circuit_ivf_pq;
pub mod commit_eval;
pub mod hash_gadgets;
pub mod ivf_flat;
pub mod ivf_flat_verify;
pub mod ivf_pq;
pub mod ivf_pq_verify;
pub mod merkle_commit;
pub mod merkle_ver;
pub mod pq_flat;
pub mod pq_flat_com;
pub mod pq_flat_verify;
pub mod prelude;
pub mod utils;

use crate::hash_gadgets::{fs_oracle, tree_depth};
use crate::ivf_pq_verify::proof::{convert_ft_set_i64, luts_gen_i64};
use crate::merkle_ver::set_based::set_based_ivf_pq_gadget;
use crate::merkle_ver::standalone_commitment::commitment_relevant_gen;
use crate::prelude::*;
use crate::utils::metrics::metrics_eval;

use crate::merkle_ver::ivf_pq_merkle::merkle_cluster_i64;
use crate::merkle_ver::set_based_proof::distance_i64;
use plonky2::plonk::circuit_data::VerifierCircuitData;
use plonky2::plonk::proof::CompressedProofWithPublicInputs;
use plonky2::util::serialization::DefaultGateSerializer;
use rayon::prelude::*;
use std::error::Error;
use std::{env, fs, io, io::Read};

static SHAPE: std::sync::OnceLock<[usize; 4]> = std::sync::OnceLock::new();
fn shape() -> [usize; 4] {
    *SHAPE.get().unwrap()
}
type Outcome = std::result::Result<(), Box<dyn Error>>;
fn words(path: &str) -> Vec<u64> {
    let input = fs::read(path).unwrap();
    assert_eq!(input.len() % 8, 0);
    input
        .chunks_exact(8)
        .map(|x| u64::from_le_bytes(x.try_into().unwrap()))
        .collect()
}
fn expected(q: &[u64], ids: &[u64], roots: &[u64]) -> Vec<u64> {
    assert_eq!((q.len(), ids.len(), roots.len()), (128, 100, 2));
    let [l, m, probes, n] = shape();
    let mut p: Vec<u64> = (0..256.max(n).max(m).max(probes) as u64).collect();
    p.push(0);
    p.extend(ids);
    p.extend(roots);
    p.extend(0..l as u64);
    for _ in 0..probes {
        p.extend(0..n as u64);
    }
    p.extend(q);
    p
}
fn verify(id: &str) -> Outcome {
    let t = Instant::now();
    let vk =
        VerifierCircuitData::<F, C, D>::from_bytes(fs::read("vk.bin")?, &DefaultGateSerializer)
            .unwrap();
    let e = words(&format!("{id}.expected"));
    let roots = words("roots.bin");
    let bytes = fs::read(format!("{id}.proof"))?;
    let proof = CompressedProofWithPublicInputs::<F, C, D>::from_bytes(bytes, &vk.common)?;
    let pi = proof
        .public_inputs
        .iter()
        .map(|x| x.to_canonical_u64())
        .collect::<Vec<_>>();
    assert_eq!(pi, expected(&e[..128], &e[128..], &roots));
    let check = Instant::now();
    vk.verify_compressed(proof)?;
    println!(
        r#"{{"query":{id},"verified":true,"compressed_verify_s":{},"load_parse_check_s":{}}}"#,
        check.elapsed().as_secs_f64(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}
struct Index {
    centers: Vec<Vec<i64>>,
    books: Vec<Vec<Vec<i64>>>,
    off: Vec<usize>,
    order: Vec<usize>,
    codes: Vec<u8>,
}
impl Index {
    fn load() -> Self {
        let buf = fs::read("snapshot.bin").unwrap();
        let mut cursor = buf.as_slice();
        let mut i64next = || {
            let mut b = [0u8; 8];
            cursor.read_exact(&mut b).unwrap();
            i64::from_le_bytes(b)
        };
        let [l, m, _, n] = shape();
        let centers = (0..l)
            .map(|_| (0..128).map(|_| i64next()).collect())
            .collect();
        let books = (0..m)
            .map(|_| {
                (0..256)
                    .map(|_| (0..128 / m).map(|_| i64next()).collect())
                    .collect()
            })
            .collect();
        let mut u32next = || {
            let mut b = [0u8; 4];
            cursor.read_exact(&mut b).unwrap();
            u32::from_le_bytes(b) as usize
        };
        let off: Vec<_> = (0..=l).map(|_| u32next()).collect();
        let order = (0..1000000).map(|_| u32next()).collect();
        assert_eq!(cursor.len(), 1000000 * m);
        assert_eq!(off[l], 1000000);
        Self {
            centers,
            books,
            off,
            order,
            codes: cursor.to_vec(),
        }
    }
    fn payload(&self, c: usize) -> (Vec<i64>, Vec<i64>, Vec<Vec<i64>>) {
        let [_, m, _, n] = shape();
        assert!(self.off[c + 1] - self.off[c] <= n);
        let mut valid = vec![0; n];
        let mut ids = vec![0; n];
        let mut codes = vec![vec![0; m]; n];
        for (i, &r) in self.order[self.off[c]..self.off[c + 1]].iter().enumerate() {
            valid[i] = 1;
            ids[i] = r as i64;
            for j in 0..m {
                codes[i][j] = self.codes[r * m + j] as i64;
            }
        }
        (valid, ids, codes)
    }
}
fn main() -> Outcome {
    let mut args: Vec<String> = env::args().collect();
    let params: [usize; 4] = args
        .drain(2..6)
        .map(|s| s.parse().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    SHAPE.set(params).unwrap();
    let [l, m, p, n] = params;
    assert!(l.is_power_of_two() && n.is_power_of_two() && m.is_power_of_two() && m <= 128);
    assert!(l * n == 2097152 && p > 0 && p <= l && n >= 256);
    if args[1] == "count" {
        let start = Instant::now();
        let rows =
            crate::merkle_ver::set_based_proof::set_based_gate(m, 256, 128 / m, l, p, n, 100, true);
        let pi = expected(&[0; 128], &[0; 100], &[0; 2]).len();
        let floor = rows + pi.div_ceil(8) + 1;
        println!(
            r#"{{"L":{l},"M":{m},"P":{p},"capacity":{n},"gates":{rows},"public_inputs":{pi},"floor":{floor},"seconds":{}}}"#,
            start.elapsed().as_secs_f64()
        );
        return Ok(());
    }
    if args[1] == "verify" {
        return verify(&args[2]);
    }
    assert_eq!(args[1], "prove");
    assert!(rayon::current_num_threads() <= 8);
    let t0 = Instant::now();
    let index = Index::load();
    let load = t0.elapsed().as_secs_f64();
    let t = Instant::now();
    let roots: Vec<u64> = (0..l)
        .into_par_iter()
        .map(|c| {
            let (v, i, p) = index.payload(c);
            merkle_cluster_i64(c as i64, v, i, p)
        })
        .collect();
    let (_, r, b, _, _) = commitment_relevant_gen(
        index.centers.clone(),
        vec![],
        vec![],
        index.books.clone(),
        roots.clone(),
    );
    let pin = [r, b];
    fs::write(
        "roots.bin",
        pin.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>(),
    )?;
    let commit = t.elapsed().as_secs_f64();
    eprintln!("All lists committed in {commit:.3}s, roots {pin:?}");
    let (n_list, n_probe, n, M, K, d, D_, top_k, merkled) =
        (l, p, n, m, 256usize, 128 / m, 128usize, 100usize, true);
    let depth = tree_depth(n_list);
    let f_t_sz = n_probe * n * M;
    let circuit_start = Instant::now();
    let mut builder = make_builder();
    let fs_hash_targets = builder.add_virtual_targets(7);
    let query_targets = builder.add_virtual_targets(D_);
    let root_targets = builder.add_virtual_target();
    let codebooks_root_targets = builder.add_virtual_target();
    let codebooks_targets = add_targets_3d(&mut builder, vec![M, K, d]);
    let ivf_center_targets = add_targets_2d(&mut builder, vec![n_list, D_]);
    let ivf_roots_targets = builder.add_virtual_targets(n_list);
    let cluster_center_targets = add_targets_2d(&mut builder, vec![n_probe, D_]);
    let valids_targets = add_targets_2d(&mut builder, vec![n_probe, n]);
    let itemss_targets = add_targets_2d(&mut builder, vec![n_probe, n]);
    let cluster_pairs_targets = add_targets_3d(&mut builder, vec![n_probe, depth, 2]);
    let vpqss_targets = add_targets_3d(&mut builder, vec![n_probe, n, M]);
    let vpqss_dis_targets = add_targets_3d(&mut builder, vec![n_probe, n, M]);
    let ordered_vpqss_item_dis_targets = add_targets_2d(&mut builder, vec![n_probe * n, 2]);
    let cluster_idx_dis_targets = add_targets_2d(&mut builder, vec![n_list, 2]);
    let f__targets = builder.add_virtual_targets(f_t_sz);
    let t__targets = builder.add_virtual_targets(f_t_sz);

    set_based_ivf_pq_gadget(
        &mut builder,
        fs_hash_targets.clone(),
        query_targets.clone(),
        top_k as usize,
        root_targets.clone(),
        codebooks_root_targets.clone(),
        codebooks_targets.clone(),
        ivf_center_targets.clone(),
        ivf_roots_targets.clone(),
        cluster_center_targets.clone(),
        valids_targets.clone(),
        itemss_targets.clone(),
        cluster_pairs_targets.clone(),
        vpqss_targets.clone(),
        vpqss_dis_targets.clone(),
        ordered_vpqss_item_dis_targets.clone(),
        cluster_idx_dis_targets.clone(),
        f__targets.clone(),
        t__targets.clone(),
        merkled,
    );

    public_targets_1d(&mut builder, query_targets.clone());

    let gates = builder.num_gates();
    let gadget = circuit_start.elapsed().as_secs_f64();
    eprintln!("Built {gates} gates in {gadget:.3}s");
    let pi_count = expected(&[0; 128], &[0; 100], &pin).len();
    assert!(
        gates + pi_count.div_ceil(8) + 1 <= (1 << 20),
        "over local domain limit"
    );
    let build_start = Instant::now();
    let data = builder.build::<C>();
    let build = build_start.elapsed().as_secs_f64();
    let padded = data.common.degree();
    let pi_len = data.common.num_public_inputs;
    eprintln!("Finished setup {padded} padded rows, {pi_len} public inputs");
    assert_eq!(pi_len, expected(&[0; 128], &[0; 100], &pin).len());
    let vk = data
        .verifier_data()
        .to_bytes(&DefaultGateSerializer)
        .unwrap();
    fs::write("vk.bin", &vk)?;
    let prep = t0.elapsed().as_secs_f64();
    println!(
        r#"{{"load_s":{load},"commit_s":{commit},"gates":{gates},"domain":{padded},"public_inputs":{pi_len},"zero_knowledge":{},"gadget_s":{gadget},"build_s":{build},"prepare_s":{prep},"workers":{},"vk_bytes":{}}}"#,
        data.common.config.zero_knowledge,
        rayon::current_num_threads(),
        vk.len()
    );
    for id in args.iter().skip(2) {
        let t = Instant::now();
        let mut query_file = fs::File::open(format!("{id}.expected"))?;
        let mut qb = [0u8; 1024];
        query_file.read_exact(&mut qb)?;
        let query: Vec<i64> = qb
            .chunks_exact(8)
            .map(|b| i64::from_le_bytes(b.try_into().unwrap()))
            .collect();
        let ivf_center = index.centers.clone();
        let ivf_roots = roots.clone();
        let codebooks = index.books.clone();
        let mut cluster_idx_dis: Vec<_> = ivf_center
            .iter()
            .enumerate()
            .map(|(i, c)| vec![i as i64, distance_i64(c.clone(), query.clone())])
            .collect();
        cluster_idx_dis.sort_by_key(|x| x[1]);
        let (mut valids, mut itemss, mut vpqss) = (vec![], vec![], vec![]);
        for c in &cluster_idx_dis[..n_probe] {
            let (v, i, p) = index.payload(c[0] as usize);
            valids.push(v);
            itemss.push(i);
            vpqss.push(p);
        }
        let actual: i64 = valids.iter().flatten().sum();
        let select = t.elapsed().as_secs_f64();
        let tw = Instant::now();
        let cluster_idxes: Vec<i64> = (0..n_probe)
            .map(|i| cluster_idx_dis[i][0].clone())
            .collect();

        let (depth, root, codebooks_root, cluster_center, cluster_pairs) = commitment_relevant_gen(
            ivf_center.clone(),
            cluster_idxes,
            vpqss.clone(),
            codebooks.clone(),
            ivf_roots.clone(),
        );

        let fs_hash = fs_oracle(
            query.clone().into_iter().map(|item| item as u64).collect(),
            7,
        );

        // 手算和ivf_center的距离并排序
        let centers: Vec<Vec<i64>> = (0..n_probe)
            .map(|i| ivf_center[cluster_idx_dis[i][0] as usize].clone())
            .collect();
        let luts = luts_gen_i64(&codebooks, &query, &centers); // (n_probe,M,K)

        // 计算vpqss_dis, 并压一个集合
        let mut vpqss_dis: Vec<Vec<Vec<i64>>> = Vec::with_capacity(n_probe); // (n_probe,n,M)
        let mut vpqss_set: Vec<Vec<i64>> = Vec::with_capacity(n_probe * n * M);
        for i in 0..n_probe {
            let mut mat: Vec<Vec<i64>> = Vec::with_capacity(n);
            for j in 0..n {
                let mut row: Vec<i64> = Vec::with_capacity(M);
                for k in 0..M {
                    let k_idx = vpqss[i][j][k];
                    let curr_dis = luts[i][k][k_idx as usize];
                    row.push(curr_dis);
                    vpqss_set.push(vec![i as i64, k as i64, k_idx, curr_dis]);
                }
                mat.push(row);
            }
            vpqss_dis.push(mat);
        }

        // 基于vpqss_dis手算ordered_vpqss_item_dis
        let max_dis: i64 = (1_i64 << 62) - 1;
        let mut ordered_vpqss_item_dis: Vec<Vec<i64>> = Vec::with_capacity(n_probe * n);
        for i in 0..n_probe {
            for j in 0..n {
                let mut curr_dis: i64 = 0;
                for k in 0..M {
                    curr_dis += vpqss_dis[i][j][k];
                }
                if valids[i][j] == 0 {
                    curr_dis = max_dis;
                }
                ordered_vpqss_item_dis.push(vec![itemss[i][j], curr_dis]);
            }
        }
        ordered_vpqss_item_dis.sort_by_key(|row| row[1]);

        // 压lut_set
        let mut lut_set: Vec<Vec<i64>> = Vec::with_capacity(n_probe * M * K);
        for i in 0..n_probe {
            for j in 0..M {
                for k in 0..K {
                    lut_set.push(vec![i as i64, j as i64, k as i64, luts[i][j][k]]);
                }
            }
        }
        let (f_, t_) = convert_ft_set_i64(vpqss_set, lut_set, fs_hash[4]);
        let f_t_sz = f_.len();

        assert_eq!([root, codebooks_root], pin);
        assert_eq!(f_t_sz, n_probe * n * M);
        let native = tw.elapsed().as_secs_f64();
        let ta = Instant::now();
        let curr_time = Instant::now();
        let mut pw = PartialWitness::new();
        input_targets_1d(&mut pw, fs_hash_targets.clone(), fs_hash)?;
        input_targets_1d_sign(&mut pw, query_targets.clone(), query)?;
        input_targets_0d(&mut pw, root_targets.clone(), root)?;
        input_targets_0d(&mut pw, codebooks_root_targets.clone(), codebooks_root)?;
        input_targets_3d_sign(&mut pw, codebooks_targets.clone(), codebooks)?;
        input_targets_2d_sign(&mut pw, ivf_center_targets.clone(), ivf_center)?;
        input_targets_1d(&mut pw, ivf_roots_targets.clone(), ivf_roots)?;
        input_targets_2d_sign(&mut pw, cluster_center_targets.clone(), cluster_center)?;
        input_targets_2d_sign(&mut pw, valids_targets.clone(), valids)?;
        input_targets_2d_sign(&mut pw, itemss_targets.clone(), itemss)?;
        input_targets_3d(&mut pw, cluster_pairs_targets.clone(), cluster_pairs)?;
        input_targets_3d_sign(&mut pw, vpqss_targets.clone(), vpqss)?;
        input_targets_3d_sign(&mut pw, vpqss_dis_targets.clone(), vpqss_dis)?;
        input_targets_2d_sign(
            &mut pw,
            ordered_vpqss_item_dis_targets.clone(),
            ordered_vpqss_item_dis,
        )?;
        input_targets_2d_sign(&mut pw, cluster_idx_dis_targets.clone(), cluster_idx_dis)?;
        input_targets_1d(&mut pw, f__targets.clone(), f_)?;
        input_targets_1d(&mut pw, t__targets.clone(), t_)?;
        println!("输入witness: {:?}", curr_time.elapsed());

        let assign = ta.elapsed().as_secs_f64();
        eprintln!("Proving query {id}, {actual} valid slots");
        let tp = Instant::now();
        let proof = data.prove(pw)?;
        let prove = tp.elapsed().as_secs_f64();
        let ts = Instant::now();
        let wire = data.compress(proof.clone())?.to_bytes();
        fs::write(format!("{id}.proof"), &wire)?;
        let send = ts.elapsed().as_secs_f64();
        let online = t.elapsed().as_secs_f64();
        let tv = Instant::now();
        data.verify(proof)?;
        let verify = tv.elapsed().as_secs_f64();
        println!(
            r#"{{"query":{id},"valid_slots":{actual},"select_s":{select},"native_witness_s":{native},"assign_s":{assign},"prove_s":{prove},"compress_write_s":{send},"online_s":{online},"verify_uncompressed_s":{verify},"compressed_bytes":{}}}"#,
            wire.len()
        );
    }
    Ok(())
}
