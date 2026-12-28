use super::*;
#[test]
fn capacity_refusal_keeps_next_reply_intact() {
    let mut bytes = vec![1u8; 24 * (K + 1)];
    bytes.extend([7u8; 24]);
    let mut input = &bytes[..];
    assert!(certificate_rows(&mut input, K + 1).is_none());
    assert_eq!(certificate_rows(&mut input, 1).unwrap(), [7; 24]);
    assert!(input.is_empty());
    let mut exact = &bytes[..24 * K];
    assert_eq!(certificate_rows(&mut exact, K).unwrap().len(), 24 * K);
    assert!(exact.is_empty());
}

#[cfg(feature = "compact")]
#[test]
fn signed_gap_pipe_checks_range_and_truncation() {
    let bound = GAP as i32;
    let a = [-bound, -1, 0, 1, bound];
    let b = a.map(i32::to_le_bytes).concat();
    assert_eq!(read_gaps(&mut b.as_slice(), a.len()), a.map(i64::from));
    for bad in [bound + 1, -bound - 1, i32::MIN] {
        assert!(std::panic::catch_unwind(|| read_gaps(&mut &bad.to_le_bytes()[..], 1)).is_err());
    }
    assert!(std::panic::catch_unwind(|| read_gaps(&mut &b[..3], 1)).is_err());
}

fn fixture() -> Vec<u8> {
    fs::read(std::env::var("PANEL_FIXTURE").expect("Use bench.py test with a fresh packet"))
        .unwrap()
}
#[test]
fn reject_altered_transcripts() {
    let key = artemis::Key::read(Path::new(&std::env::var("TEST_VK").unwrap()), None);
    let packet = fixture();
    verify(&key, &packet, false);
    verify(&key, &packet, true);
    let mut rejected = vec![];
    let bad = |b: &[u8]| {
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| verify(&key, b, false))).is_err()
    };
    let (raw, _) = parse(&packet);
    let mut change = |name: &str, f: fn(&mut Proof)| {
        let (_, mut p) = parse(&packet);
        f(&mut p);
        let b = frame(raw, &p);
        assert!(bad(&b), "{name}");
        rejected.push(name.to_string());
    };
    change("lookup root", |p| p.lookup_root[0] ^= 1);
    change("lookup value", |p| p.post.values[0][31] ^= 1);
    change("lookup salt", |p| p.post.salts[0][3] ^= 1);
    change("lookup path", |p| p.post.siblings[3][13] ^= 1);
    change("lookup missing opening", |p| {
        p.post.values.pop();
    });
    change("lookup reordered", |p| p.post.values.swap(0, 1));
    change("lookup substituted", |p| p.post = p.seed.clone());
    change("early root", |p| p.root[0] ^= 1);
    change("sampling position order", |p| p.seed.values.swap(0, 1));
    change("sampled symbol", |p| p.seed.values[0][1] ^= 1);
    change("sampled salt", |p| p.seed.salts[1][2] ^= 1);
    change("missing path", |p| {
        p.seed.siblings.pop();
    });
    change("answer alias", |p| p.answers.salts[9][2] ^= 1);
    change("answer paths", |p| p.answers.paths.swap(2, 10));
    change("reordered answer aliases", |p| p.answers.salts.swap(2, 10));
    change("masked scalar", |p| p.auth.values[0][0] ^= 1);
    change("scalar overflow", |p| p.auth.values[0][31] = 255);
    change("opening knowledge", |p| p.auth.responses[0][0][0] ^= 1);
    change("IPA cross term", |p| p.auth.rounds[4][2][0][2] ^= 1);
    change("IPA finish", |p| p.auth.z[3][1][2] ^= 1);
    #[cfg(feature = "compact")]
    {
        change("product initial", |p| p.product.total += E::ONE);
        change("product terminal denominator", |p| {
            p.product.terminal[0] += E::ONE
        });
        change("product terminal inverse", |p| {
            p.product.terminal[11] += E::ONE
        });
        change("product terminal length", |p| {
            p.product.terminal.pop();
        });
        change("product seventh coefficient", |p| {
            p.product.rounds[3][6] += E::ONE
        });
        change("product omitted round", |p| {
            p.product.rounds.pop();
        });
        change("product extra coefficient", |p| {
            p.product.rounds[8].push(E::ZERO)
        });
    }
    change("quadratic sum", |p| p.gates[1].total += E::ONE);
    change("cubic coefficient", |p| p.gates[0].rounds[2][2] += E::ONE);
    change("cubic terminal", |p| p.gates[0].terminal[1] += E::ONE);
    change("missing cubic round", |p| {
        p.gates[0].rounds.pop();
    });
    change("extra quadratic coefficient", |p| {
        p.gates[1].rounds[0].push(E::ONE)
    });
    change("sumcheck order", |p| p.gates.swap(0, 1));
    change("WHIR base", |p| p.opening.base_case.masked_claim += E::ONE);
    change("WHIR order", |p| p.opening.rounds.swap(0, 1));
    change("WHIR root", |p| {
        p.cap = p.opening.rounds[0].commitment.clone()
    });
    for (name, i) in [
        ("C_D", 0),
        ("C_F", 33),
        ("q", 73),
        ("k", 64 + DIM),
        ("id", 68 + DIM),
        ("coordinate", 73 + DIM),
        ("nonzero padding", packet.len() - 1),
    ] {
        let mut v = packet.clone();
        v[i] ^= 1;
        assert!(bad(&v));
        rejected.push(name.to_string());
    }
    let mut b = packet.clone();
    b[72 + 2 * DIM..76 + 2 * DIM].copy_from_slice(&packet[68 + DIM..72 + DIM]);
    assert!(bad(&b));
    rejected.push("duplicate ID".into());
    assert!(bad(&packet[1..]));
    rejected.push("short".into());
    let mut b = packet;
    b.push(0);
    assert!(bad(&b));
    rejected.push("long".into());
    fs::write(
        "results/rejections.json",
        serde_json::to_vec_pretty(&rejected).unwrap(),
    )
    .unwrap();
}

#[test]
fn oracle_geometry() {
    use p3_whir::pcs::proof::QueryOpenings;
    // At depth d, at most min(2^d, t) frontier nodes can be occupied.
    // Summing 2*parents - children over the tree bounds the sibling count.
    fn limit(height: usize, t: usize) -> usize {
        assert!(height.is_power_of_two() && t > 0 && t <= height / 2);
        2 + (1..height.ilog2()).map(|d| t.min(1 << d)).sum::<usize>() - t
    }
    fn fill(opening: &mut QueryOpenings<F, E, <M as Mmcs<F>>::MultiProof>, n: usize) {
        match opening {
            QueryOpenings::Base(o) => o.proof.sibling_hashes.resize(n, [0; 32]),
            QueryOpenings::Extension(o) => o.proof.sibling_hashes.resize(n, [0; 32]),
        }
    }
    let cfg = cfg(LOG);
    let packet = fixture();
    let (_, mut pmax) = parse(&packet);
    pmax.answers.paths.resize(limit(W, 100), [0; 32]);
    let draws = seed::Q;
    for part in [&mut pmax.seed, &mut pmax.post] {
        part.salts.resize(draws, [0; 32]);
        part.values.resize(draws, vec![0; 32]);
        part.siblings.resize(limit(2 * K, draws), [0; 32]);
    }
    let pc = &mut pmax.opening;
    let mut rounds = vec![];
    for i in 0..=cfg.inner.n_rounds() {
        let p = if i == cfg.inner.n_rounds() {
            cfg.inner.final_round_config()
        } else {
            cfg.inner.round_parameters[i].clone()
        };
        let height = p.domain_size >> p.folding_factor;
        let spots = p.num_queries;
        let coins = cfg.oracle_randomness[i];
        assert_eq!(coins, spots + RESERVE);
        let siblings = limit(height, spots);
        if i == cfg.inner.n_rounds() {
            fill(&mut pc.base_case.source_openings, siblings);
            pc.base_case
                .fresh_main_openings
                .proof
                .sibling_hashes
                .resize(siblings, [0; 32]);
        } else {
            fill(&mut pc.rounds[i].openings, siblings);
            assert_eq!(cfg.switch_masks[i].message_len, coins + p.ood_samples);
        }
        let m = 1usize << p.num_variables;
        let jb = 1.05 * ((m + coins) as f64 / height as f64).sqrt();
        let bits = -jb.log2() * (spots as f64);
        assert!(bits >= 136.0);
        rounds.push(json!({"message_rows":m,"spots":spots,"coins":coins,"height":height,"fold_log":p.folding_factor,"pow_bits":p.pow_bits,"nominal_spot_exponent":bits,"ood":p.ood_samples}));
    }
    let groups = cfg.mask_groups();
    let masks = groups.iter().enumerate().map(|(i,g)| {
        let a=g.shape;
        assert_eq!(a.randomness_len,cfg.mask_queries+RESERVE);
        pc.base_case.carried_mask_openings[i].proof.sibling_hashes.resize(limit(a.domain_size,cfg.mask_queries),[0;32]);
        json!({"height":a.domain_size,"width":g.width,"message_rows":a.message_len,"coins":a.randomness_len,"spots":cfg.mask_queries})
    }).collect::<Vec<_>>();
    for (opening, batch) in pc
        .base_case
        .fresh_mask_openings
        .iter_mut()
        .zip(cfg.fresh_mask_batching.batches(&groups))
    {
        opening
            .proof
            .sibling_hashes
            .resize(limit(batch.domain_size, cfg.mask_queries), [0; 32]);
    }
    let max_bytes = bincode::serialized_size(&pmax).unwrap() as usize;
    eprintln!("max payload {max_bytes}, frame {FRAME}");
    assert!(max_bytes <= FRAME);
    let path = "results/geometry.json";
    fs::write(
        path,
        serde_json::to_vec_pretty(
            &json!({"profile":PROFILE,"mask_spots":cfg.mask_queries,"rounds":rounds,"masks":masks,"payload_bound":max_bytes,"frame":FRAME}),
        )
        .unwrap(),
    )
    .unwrap();
}
