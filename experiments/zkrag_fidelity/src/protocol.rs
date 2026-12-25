use super::*;
pub struct Statement {
    pub q: Vec<u8>,
    pub counts: Vec<usize>,
    pub ef: usize,
    pub ans: Vec<(usize, Vec<u8>)>,
    pub cmin: (usize, usize),
    pub rmax: (usize, usize),
}
impl Statement {
    pub fn from_trace(g: &Graph, t: &search::Trace, q: &[u8], ef: usize, k: usize) -> Self {
        Self {
            q: q.to_vec(),
            counts: t.counts.clone(),
            ef,
            ans: t.final_r[..k]
                .iter()
                .map(|&(_, i)| (i, g.point(i).to_vec()))
                .collect(),
            cmin: t.cmin,
            rmax: t.rmax,
        }
    }
    pub fn encode(&self) -> Vec<u8> {
        let mut b = vec![];
        for x in [self.ef, self.ans.len()]
            .iter()
            .chain(&self.counts)
            .chain(&[self.cmin.0, self.cmin.1, self.rmax.0, self.rmax.1])
        {
            b.extend((*x as u32).to_le_bytes());
        }
        for (i, x) in &self.ans {
            b.extend(((*i - 1) as u32).to_le_bytes());
            b.extend(x);
        }
        b
    }
    pub fn parse(q: &[u8], bytes: &[u8], ef: usize, k: usize) -> Self {
        assert_eq!(q.len(), D);
        assert_eq!(bytes.len(), 44 + k * (D + 4));
        assert!(k > 0 && k <= ef && ef <= 256);
        let a: Vec<_> = ints(&bytes[..44]).into_iter().map(|x| x as usize).collect();
        assert_eq!(&a[..2], [ef, k]);
        let counts = a[2..7].to_vec();
        assert!(
            counts.iter().all(|&n| n > 0 && n <= 512) && counts[..4].iter().sum::<usize>() <= 128
        );
        let cmin = (a[7], a[8]);
        let rmax = (a[9], a[10]);
        assert!(cmin.0 > rmax.0 && cmin.0 <= INF && cmin.1 <= DB && rmax.1 > 0 && rmax.1 <= DB);
        assert_eq!(cmin.1 == 0, cmin.0 == INF);
        let mut ids = std::collections::BTreeSet::new();
        let ans = bytes[44..]
            .chunks_exact(132)
            .map(|a| {
                let i = ints(&a[..4])[0] as usize + 1;
                assert!(i <= DB && ids.insert(i));
                (i, a[4..].to_vec())
            })
            .collect();
        Self {
            q: q.to_vec(),
            counts,
            ef,
            ans,
            cmin,
            rmax,
        }
    }
    pub fn bind(&self) -> Vec<u8> {
        let mut v = self.q.clone();
        v.extend(self.encode());
        v
    }
}
pub fn panel(args: &[String]) {
    let pr = args[1] == "prove";
    let dir = &args[2];
    let ef: usize = args[3].parse().unwrap();
    let k: usize = args[4].parse().unwrap();
    let now = Instant::now();
    let key = pcs::Keys::load("evidence", pr);
    let graph = pr.then(Graph::load);
    let ids = if args.len() > 5 {
        args[5..]
            .iter()
            .map(|a| a.parse::<usize>().unwrap())
            .collect::<Vec<_>>()
    } else {
        PANEL.to_vec()
    };
    let qs = if pr { search::queries() } else { vec![] };
    if pr {
        fs::create_dir_all(dir).unwrap();
    }
    println!(
        "{}",
        json!({"key":hex::encode(key.binding),"prepare_s":now.elapsed().as_secs_f64(),"workers":rayon::current_num_threads(),"prover":pr,"efS":ef,"k":k})
    );
    for i in ids {
        let file = |ext: &str| format!("{dir}/{i}.{ext}");
        let q = if pr {
            let a = qs[i * D..(i + 1) * D].to_vec();
            fs::write(file("query"), &a).unwrap();
            a
        } else {
            fsbytes(&file("query"))
        };
        let body = (!pr).then(|| fsbytes(&file("proof")));
        let resp = (!pr).then(|| fsbytes(&file("response")));
        let timer = Instant::now();
        let t = graph
            .as_ref()
            .map(|g| search::run(g, &q, ef))
            .unwrap_or_default();
        let search_s = timer.elapsed().as_secs_f64();
        let response = resp.unwrap_or_else(|| {
            Statement::from_trace(graph.as_ref().unwrap(), &t, &q, ef, k).encode()
        });
        let p = Statement::parse(&q, &response, ef, k);
        let mut s = pcs::Session::new(&key, &p.bind(), body);
        let start = Instant::now();
        s.full(graph.as_ref(), &p, &t);
        let core = start.elapsed().as_secs_f64();
        let now = Instant::now();
        if pr {
            fs::write(file("response"), &response).unwrap();
            fs::write(file("proof"), &s.proof).unwrap();
        }
        let io = now.elapsed().as_secs_f64();
        let count = s.pos;
        let cols = s.commits;
        let evals = s.openings;
        let stats = std::mem::take(&mut s.stats);
        let marks = std::mem::take(&mut s.marks);
        let sums = s.sums;
        let logups = s.logups;
        let hybrid = s.hybrid_count;
        let max_masks = s.cols.iter().map(|v| v.evals.borrow().len()).max();
        let proof = std::mem::take(&mut s.proof);
        drop(s);
        drop(t);
        let elapsed = timer.elapsed().as_secs_f64();
        println!(
            "{}",
            json!({"qid":i,"elapsed_s":elapsed,"core_s":core,"io_s":io,"native_s":search_s,"proof_bytes":count,
 "sha256":hash(&proof),"result_bytes":response.len(),"counts":p.counts,"cmin_d_id":p.cmin,"rmax_d_id":p.rmax,
 "stats":stats,"offsets":marks,"commitments":cols,"evals":evals,"sumchecks":sums,"logups":logups,"hybrid":hybrid,"max_mask_uses":max_masks})
        );
    }
}
