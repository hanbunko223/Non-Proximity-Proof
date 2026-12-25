use super::*;
use std::collections::HashMap;
// Fixed row and column schedule shared by native execution, Halo2 and CQ.
pub const G: usize = M + 2;
pub const B: usize = if EF > 2 * M { EF + 1 } else { 2 * M + 1 };
pub const ENDG: usize = TG * G;
pub const BASE: usize = ENDG + 1;
pub const OUT: usize = BASE + TB * B;
pub const LEN: usize = OUT + B;
// Every squared byte distance is at most 128 * 255^2. No ID in this key.
pub const INF: usize = (1 << 23) - 1;
pub const DIGIT: usize = 1 << 12;
const _: () = assert!(
    D * 255 * 255 < INF
        && INF < DIGIT * DIGIT
        && N < DIGIT * DIGIT
        && TB < DIGIT
        && K <= EF
        && 2 * M <= EF
);
pub const EDGE: usize = D + 1;
pub const BOT: usize = EDGE + WIDTH[1];
pub const QC: usize = BOT + WIDTH[2];
pub const LV: usize = QC + D;
macro_rules! cols {($x:ident;$y:ident,$($z:ident,)*)=>{pub const $y:usize=$x+1;cols!($y;$($z,)*);};($x:ident;)=>{}}
cols!(LV;ZERO,INVERSE,RAW,MIN,NEXT_LV,CI,CD,CP,SEL,SID,SD,S0,TV,TD,CONS,PREV,PAD_INV,ND,WI,WD,WP,WORST,SORT_FLAG,SORT_ID,FIRST,HIST_ID,SEL_INV,LIMBS,);
pub const ADVICE: usize = LIMBS + 9;
pub const START: usize = 0;
cols!(START;RUN,GREEDY,GN,DROP,DIST,TAG,SEED,BS,CAN,NB,ASC,INIT,ANSWER,LAST,RANGE,BEAM_INIT,ALL_CAN,NR,);
pub fn flags(i: usize) -> [usize; NR] {
    let mut a = [0; NR];
    a[START] = (i == 0) as usize;
    a[RUN] = (i + 1 < LEN) as usize;
    a[LAST] = (i + 1 == LEN) as usize;
    if i < DIGIT {
        a[RANGE] = i;
    }
    if i < ENDG {
        a[GREEDY] = (i % G == 0) as usize;
        a[GN] = (i % G != 0) as usize;
        a[DROP] = (i % G == G - 1) as usize;
        a[TAG] = i / G + 1;
        a[DIST] = 1;
    } else if i == ENDG {
        a[SEED] = 1;
        a[DIST] = 1;
    } else if i < LEN {
        let t = (i - BASE) / B;
        let j = (i - BASE) % B;
        a[TAG] = t + 1;
        a[BS] = (j == 0 && t < TB) as usize;
        a[CAN] = (j > 0 && t < TB) as usize;
        a[NB] = (j > 0 && j <= 2 * M && t < TB) as usize;
        a[DIST] = a[NB];
        a[ALL_CAN] = (j > 0) as usize;
        a[ASC] = (j > 0 && j < EF) as usize;
        a[INIT] = (t == 0 && j > 1) as usize;
        a[BEAM_INIT] = (t == 0 && j == 1) as usize;
        a[ANSWER] = (t == TB && j > 0 && j <= K) as usize;
    }
    a
}
pub fn selected(t: usize, i: usize) -> bool {
    let f = flags(i);
    match t {
        0 => f[DIST] + f[ANSWER] > 0,
        1 => f[GREEDY] > 0,
        _ => f[BS] > 0,
    }
}
pub fn col0(t: usize) -> usize {
    [0, EDGE, BOT][t]
}
pub struct Trace {
    pub w: Vec<Vec<F>>,
    pub requests: [Vec<(usize, usize)>; 3],
    pub answers: Vec<u8>,
    pub query: Vec<u8>,
}
fn get(v: &[u32], i: usize, w: usize) -> &[u32] {
    &v[i * w..(i + 1) * w]
}
pub fn public(q: &[u8], ans: &[u8]) -> Result<Vec<F>> {
    ensure!(q.len() == D && ans.len() == K * (D + 4));
    let mut a: Vec<F> = q.iter().map(|x| fr(*x as usize)).collect();
    a.resize(D + K * (D + 1), F::ZERO);
    let mut ids = std::collections::HashSet::new();
    for (i, r) in ans.chunks_exact(D + 4).enumerate() {
        let id = u32::from_le_bytes(r[..4].try_into().unwrap()) as usize;
        ensure!(id < N && ids.insert(id));
        a[D + i] = fr(id + 1);
        for j in 0..D {
            a[D + K * (j + 1) + i] = fr(r[4 + j] as usize)
        }
    }
    Ok(a)
}
impl Trace {
    fn limbs(&mut self, i: usize, slot: usize, x: usize) {
        assert!(x < DIGIT * DIGIT);
        for j in 0..2 {
            self.w[LIMBS + 2 * slot + j][i] = fr((x >> (12 * j)) & (DIGIT - 1));
        }
    }
    fn embed(&mut self, g: &Graph, i: usize, id: usize, key: usize) {
        self.requests[0].push((i, id));
        self.w[0][i] = fr(id);
        self.w[RAW][i] = fr(key);
        self.w[ZERO][i] = fr((id == 0) as usize);
        self.w[INVERSE][i] = fr(id).invert().unwrap_or(F::ZERO);
        if id != 0 {
            for (j, x) in g.xyz(id).iter().enumerate() {
                self.w[1 + j][i] = fr(*x as usize);
            }
        }
    }
    fn edge(&mut self, t: usize, i: usize, e: &[u32]) {
        for (j, v) in e.iter().enumerate() {
            self.w[col0(t) + j][i] = fr(*v as usize);
        }
    }
}
impl Graph {
    pub fn xyz(&self, id: usize) -> &[u8] {
        &self.db[(id - 1) * D..id * D]
    }
    fn dist(&self, q: &[u8], id: usize) -> usize {
        if id == 0 {
            return INF;
        }
        self.xyz(id)
            .iter()
            .zip(q)
            .map(|(a, b)| (*a as i32 - *b as i32).pow(2) as usize)
            .sum::<usize>()
    }
    // Figure 4, same decisions with and without materializing the witness.
    pub fn search(&self, q: &[u8], save: bool) -> (Vec<usize>, Option<Trace>) {
        let mut tr = save.then(|| Trace {
            w: vec![vec![F::ZERO; LEN]; ADVICE],
            requests: Default::default(),
            query: q.to_vec(),
            answers: Vec::new(),
        });
        let (mut id, mut layer) = (ENTRY, HEIGHT);
        for t in 0..TG {
            let row = self.pos[&(id, layer)];
            let e = get(&self.upper, row, WIDTH[1]);
            let mut best = (INF, 0, 0);
            let mut keys = [0; G];
            for j in 0..G {
                let (x, h) = (e[2 * j] as usize, e[2 * j + 1] as usize);
                let d = self.dist(q, x);
                if j > 0 {
                    // Fig. 4 selects by distance, then level. Use original
                    // ID only to pick a reproducible witness among equal ties.
                    best = best.min((d, h, x));
                }
                keys[j] = d;
                if let Some(r) = &mut tr {
                    let i = t * G + j;
                    r.w[LV][i] = fr(h);
                    r.embed(self, i, x, d);
                    r.edge(1, i, e);
                }
            }
            if let Some(r) = &mut tr {
                r.requests[1].push((t * G, row));
                for j in 0..G {
                    let i = t * G + j;
                    r.w[MIN][i] = fr(best.0);
                    r.w[NEXT_LV][i] = fr(best.1);
                    if j > 0 {
                        let delta = if j == G - 1 {
                            best.1 - e[2 * j + 1] as usize
                        } else {
                            0
                        };
                        r.limbs(i, 0, keys[j] - best.0 - delta);
                    }
                }
            }
            (id, layer) = (best.2, best.1);
        }
        let seed = self.dist(q, id);
        let mut seen = HashMap::from([(id, 0usize)]);
        let blank = (INF, 0usize, 0usize);
        let mut heap = vec![blank; EF];
        heap[0] = (seed, id, 0);
        if let Some(r) = &mut tr {
            r.embed(self, ENDG, id, seed);
            r.w[LV][ENDG] = fr(layer);
            r.w[HIST_ID][ENDG] = fr(id);
            r.w[FIRST][ENDG] = F::ONE;
        }
        for t in 0..=TB {
            let base = BASE + t * B;
            let pick = heap[..EF].iter().position(|x| x.1 != 0 && x.2 == 0);
            let (sd, target, _) = pick.map(|p| heap[p]).unwrap_or(blank);
            if let Some(r) = &mut tr {
                for j in 0..EF {
                    let i = base + j + 1;
                    let (d, x, p) = heap[j];
                    r.w[CI][i] = fr(x);
                    r.w[CD][i] = fr(d);
                    r.w[CP][i] = fr(p);
                    r.w[PAD_INV][i] = (fr(d) - fr(INF)).invert().unwrap_or(F::ZERO);
                    if j + 1 < EF {
                        r.limbs(i, 1, heap[j + 1].0 - d);
                    }
                    if t < TB {
                        r.w[TV][i] = fr(if p == 0 { x } else { 0 });
                        r.w[TD][i] = fr(if p == 0 { d } else { INF });
                        r.w[SEL][i] = fr((pick == Some(j)) as usize);
                        r.limbs(i, 0, (if p == 0 { d } else { INF }) - sd);
                    }
                }
            }
            if t == TB {
                break;
            }
            if let Some(j) = pick {
                heap[j].2 = 1;
            }
            let e = get(&self.bottom, target, WIDTH[2]);
            if let Some(r) = &mut tr {
                r.requests[2].push((base, target));
                for i in base..base + B {
                    r.edge(2, i, e);
                    r.w[SID][i] = fr(target);
                    r.w[SD][i] = fr(sd);
                    r.w[S0][i] = fr((target == 0) as usize);
                }
                r.w[SEL_INV][base] = fr(target).invert().unwrap_or(F::ZERO);
            }
            for j in 0..2 * M {
                let x = e[j + 1] as usize;
                let d = self.dist(q, x);
                let seen_t = seen.get(&x).copied();
                let cons = seen_t.is_some() || x == 0;
                let item = if cons {
                    // Section 5.2.3 retains the ID and substitutes infinity.
                    // ID-zero padding wins ties at infinity in the retained set.
                    (INF, x, 0)
                } else {
                    seen.insert(x, t + 1);
                    (d, x, 0)
                };
                heap.push(item);
                if let Some(r) = &mut tr {
                    let i = base + j + 1;
                    r.embed(self, i, x, d);
                    r.w[CONS][i] = fr(cons as usize);
                    r.w[HIST_ID][i] = fr(x);
                    r.w[FIRST][i] = fr((!cons) as usize);
                    r.w[ND][i] = fr(item.0);
                    if let Some(p) = seen_t {
                        assert!(p < t + 1);
                        r.w[PREV][i] = fr(p);
                        r.w[LIMBS + 8][i] = fr(t - p);
                    }
                }
            }
            heap.sort_unstable();
            if let Some(r) = &mut tr {
                let threshold = heap[EF - 1].0;
                for j in 0..2 * M {
                    let i = base + j + 1;
                    let (d, x, p) = heap[EF + j];
                    r.w[WI][i] = fr(x);
                    r.w[WD][i] = fr(d);
                    r.w[WP][i] = fr(p);
                    r.w[WORST][i] = fr(threshold);
                    r.limbs(i, 2, d - threshold);
                }
            }
            heap.truncate(EF);
        }
        let ids = heap[..K].iter().map(|x| x.1 - 1).collect();
        if let Some(r) = &mut tr {
            let mut pairs: Vec<_> = (0..LEN)
                .map(|i| {
                    (
                        1 - (r.w[FIRST][i] == F::ONE) as usize,
                        u32::from_le_bytes(r.w[HIST_ID][i].to_repr()[..4].try_into().unwrap())
                            as usize,
                    )
                })
                .collect();
            pairs.sort_unstable();
            for i in 0..LEN {
                let (f, v) = pairs[i];
                r.w[SORT_FLAG][i] = fr(f);
                r.w[SORT_ID][i] = fr(v);
                if i + 1 < LEN && pairs[i + 1].0 == 0 {
                    r.limbs(i, 3, pairs[i + 1].1 - v - 1);
                }
                for (j, x) in q.iter().enumerate() {
                    r.w[QC + j][i] = fr(*x as usize);
                }
            }
            for (j, (_, id, _)) in heap.iter().take(K).enumerate() {
                r.answers.extend(((*id - 1) as u32).to_le_bytes());
                r.answers.extend(self.xyz(*id));
                r.embed(self, OUT + j + 1, *id, 0);
            }
        }
        (ids, tr)
    }
}
pub fn replay() -> Result<()> {
    let g = Graph::load()?;
    let q = data("queries")?;
    let gt = u32s(&data("gt")?);
    let gold = u32s(&data("predictions")?);
    ensure!(gt.len() == 10000 * K && gold.len() == gt.len() && q.len() == D * 10000);
    let start = Instant::now();
    let all: Vec<_> = q
        .par_chunks_exact(D)
        .map(|q| g.search(q, false).0)
        .collect();
    let elapsed = start.elapsed().as_secs_f64();
    let mut hits = 0;
    for (i, y) in all.iter().enumerate() {
        ensure!(y == &gold[i * K..i * K + K], "rank mismatch {i}");
        hits += y
            .iter()
            .filter(|id| gt[i * K..(i + 1) * K].contains(id))
            .count();
    }
    println!(
        "{}",
        json!({"ranked_agreement":true,"all_queries":10000,"hits":hits,"recall":hits as f64/1e6,"wall_s":elapsed})
    );
    Ok(())
}
