use super::{circuit::Search, trace::*, *};
fn pilot() -> Result<Trace> {
    let g = Graph::load()?;
    let q = fs::read("evidence/fixture/6194.query")?;
    Ok(g.search(&q, true).1.unwrap())
}
#[test]
fn public_checks() -> Result<()> {
    let a = fs::read("evidence/fixture/6194.answer")?;
    let q = fs::read("evidence/fixture/6194.query")?;
    assert!(public(&q[..127], &a).is_err());
    assert!(public(&q, &a[..a.len() - 1]).is_err());
    let mut changed = a.clone();
    changed[..4].copy_from_slice(&(N as u32).to_le_bytes());
    assert!(public(&q, &changed).is_err());
    for (t, n) in [8795, 11, 130].into_iter().enumerate() {
        assert_eq!((0..H).filter(|i| selected(t, *i)).count(), n);
    }
    Ok(())
}
#[test]
fn changes_to_execution_fail() -> Result<()> {
    let mut tr = pilot()?;
    let pi = public(&tr.query, &tr.answers)?;
    let prior = (BASE + 1..OUT)
        .find(|i| flags(*i)[NB] == 1 && tr.w[CONS][*i] == F::ONE && tr.w[ZERO][*i] == F::ZERO)
        .unwrap();
    for (col, i) in [
        (EDGE + 2, 0),
        (RAW, ENDG),
        (MIN, G - 1),
        (NEXT_LV, G - 1),
        (LIMBS, G - 1),
        (ND, prior),
        (PAD_INV, BASE + 1),
        (SEL, BASE + 1),
        (PREV, prior),
        (WORST, BASE + 1),
        (CI, OUT + 1),
        (SORT_ID, 0),
    ] {
        tr.w[col][i] += F::ONE;
        let proof = halo2::dev::MockProver::run(LOG_H, &Search(Some(&tr)), vec![pi.clone()])?;
        assert!(proof.verify().is_err(), "accepted mutation at {col}/{i}");
        tr.w[col][i] -= F::ONE;
    }
    Ok(())
}
#[test]
#[ignore = "requires the private quotient cache, run before cleanup"]
fn wrong_upper_row_rejected() -> Result<()> {
    let mut tr = pilot()?;
    let p = halo::params()?;
    let key = halo::vk()?;
    let dom = halo::domain()?;
    let k = halo::pk(&p, key.clone())?;
    let tab = cq::tables(&p)?;
    let sk = cq::secrets()?;
    let (hp, pad) = halo::prove(&p, &k, dom, &tr)?;
    halo::verify(&p, &key, dom, &tr.query, &tr.answers, &hp)?;
    let mut body = Vec::new();
    for t in 0..3 {
        body.extend(cq::prove(
            t,
            dom,
            &hp,
            &tr,
            &pad,
            &p,
            &tab[t],
            &sk[t],
            &mut Default::default(),
        )?);
    }
    cq::verify(dom, &hp, &body, &p, &tab)?;
    // Keep every circuit value fixed and redirect the first lookup from
    // the graph entry to the committed all-zero padding row.
    assert_ne!(tr.requests[1][0].1, 0);
    tr.requests[1][0].1 = 0;
    let changed = cq::prove(
        1,
        dom,
        &hp,
        &tr,
        &pad,
        &p,
        &tab[1],
        &sk[1],
        &mut Default::default(),
    )?;
    body[320..640].copy_from_slice(&changed);
    assert!(cq::verify(dom, &hp, &body, &p, &tab).is_err());
    Ok(())
}

#[test]
fn distance_and_layer_constraints_match_walk() -> Result<()> {
    let t = pilot()?;
    let mut drops = 0;
    let mut moves = 0;
    for step in 0..TG {
        let start = step * G;
        for i in start + 1..start + G {
            let u = t.w[RAW][i];
            let chosen = t.w[RAW][start + G];
            let level = t.w[LV][start + G];
            assert_eq!(t.w[MIN][i], chosen);
            assert_eq!(t.w[NEXT_LV][i], level);
            let diff = if i == start + G - 1 {
                level - t.w[LV][i]
            } else {
                F::ZERO
            };
            assert!(diff == F::ZERO || diff == F::ONE);
            assert_eq!(
                u - chosen - diff,
                t.w[LIMBS][i] + fr(DIGIT) * t.w[LIMBS + 1][i]
            );
            if i == start + G - 1 && t.w[LV][start] != F::ZERO {
                if diff == F::ZERO {
                    assert_eq!(u, chosen);
                    drops += 1;
                } else {
                    assert_ne!(u, chosen);
                    moves += 1;
                }
            }
        }
    }
    assert!(drops > 0 && moves > 0);
    let mut old = 0;
    for i in BASE..OUT {
        if flags(i)[NB] == 1 && t.w[ZERO][i] == F::ZERO && t.w[CONS][i] == F::ONE {
            assert_eq!(t.w[ND][i], fr(INF));
            assert_ne!(t.w[0][i], F::ZERO);
            old += 1;
        }
    }
    assert!(old > 0);
    Ok(())
}
