// Algorithms 1--3 on the frozen FAISS graph. ID 0 is reserved for padding.
use super::*;
use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashSet},
};
pub fn dist(g: &Graph, q: &[u8], i: usize) -> usize {
    if i == 0 {
        return INF;
    }
    g.point(i)
        .iter()
        .zip(q)
        .map(|(&x, &y)| (x as isize - y as isize).pow(2) as usize)
        .sum()
}
#[derive(Default)]
pub struct Trace {
    pub counts: Vec<usize>,
    pub rows: Vec<usize>,
    pub d: std::collections::HashMap<usize, usize>,
    pub final_r: Vec<(usize, usize)>,
    pub popped: Vec<usize>,
    pub boundary: Vec<usize>,
    pub cmin: (usize, usize),
    pub rmax: (usize, usize),
}
pub fn run(g: &Graph, q: &[u8], ef: usize) -> Trace {
    let mut t = Trace::default();
    let mut ep = g.entry;
    let mut metric = |id| *t.d.entry(id).or_insert_with(|| dist(g, q, id));
    let mut score = metric(ep);
    for h in (1..=g.height).rev() {
        let mut r = 0;
        loop {
            let old = ep;
            let row = g.upper[&(h, old)];
            r += 1;
            t.rows.push(row);
            for &j in &g.edge(row)[2..34] {
                let i = j as usize;
                if i != 0 && metric(i) < score {
                    ep = i;
                    score = metric(i)
                }
            }
            if old == ep {
                break;
            }
        }
        t.counts.push(r);
    }
    let mut c = BinaryHeap::from([Reverse((score, ep))]);
    let mut res = BinaryHeap::from([(score, ep)]);
    let mut vis = HashSet::from([0, ep]);
    while let Some(&Reverse((s, id))) = c.peek() {
        let &(limit, b) = res.peek().unwrap();
        if s > limit {
            break;
        }
        c.pop();
        t.boundary.push(b);
        t.rows.push(id);
        for &raw in &g.edge(id)[2..] {
            let j = raw as usize;
            if !vis.insert(j) {
                continue;
            }
            let pair = (metric(j), j);
            c.push(Reverse(pair));
            res.push(pair);
            if res.len() > ef {
                t.popped.push(res.pop().unwrap().1);
            }
        }
    }
    t.counts.push(t.boundary.len());
    t.cmin = c.peek().map(|v| v.0).unwrap_or((INF, 0));
    t.rmax = *res.peek().unwrap();
    t.final_r = res.into_sorted_vec();
    assert_eq!(t.final_r.len(), ef);
    t
}
pub fn queries() -> Vec<u8> {
    let q = fsbytes("../../results/rag/queries.bin");
    assert_eq!(
        hash(&q),
        "87b83b0626795d2536145a0c3ff99207fe43db3c2fc2d725716ceed9d0266d14"
    );
    q
}
pub fn accuracy() {
    let g = Graph::load();
    let qs = queries();
    let truth = ints(&fsbytes("../../results/rag/gt.bin"));
    let refids = ints(&fsbytes("../../results/replication/zk/hnsw.bin"));
    let start = Instant::now();
    let result: Vec<_> = qs
        .par_chunks_exact(D)
        .enumerate()
        .map(|(i, q)| {
            let t = run(&g, q, 128);
            let ids: Vec<u32> = t.final_r[..100].iter().map(|x| x.1 as u32 - 1).collect();
            assert_eq!(ids, &refids[100 * i..100 * i + 100]);
            let hits = ids
                .iter()
                .filter(|x| truth[100 * i..100 * i + 100].contains(x))
                .count();
            (
                i,
                hits,
                t.counts.iter().take(4).sum::<usize>() * 32,
                t.counts[4] * 64,
                t.d.len(),
            )
        })
        .collect();
    assert_eq!(result.len(), 10000);
    let elapsed = start.elapsed().as_secs_f64();
    let hits = result.iter().map(|t| t.1).sum::<usize>();
    let mut out = String::from("qid,hits,upper_steps,base_steps,unique_scored\n");
    for (i, a, b, c, d) in &result {
        out += &format!("{i},{a},{b},{c},{d}\n")
    }
    fs::write("evidence/accuracy.csv", out).unwrap();
    println!(
        "{}",
        json!({"hits":hits,"recall":hits as f64/1e6,"queries":10000,"ranked_positions_equal":1_000_000,"seconds_including_comparison":elapsed,"panel":PANEL.iter().map(|&i|result[i]).collect::<Vec<_>>()})
    )
}
