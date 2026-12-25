use super::{halo::*, trace::*, *};
use halo2::plonk::VerifyingKey;
struct Context {
    par: Par,
    key: VerifyingKey<P>,
    tabs: Vec<cq::Table>,
    dom: F,
}
impl Context {
    fn load() -> Result<Self> {
        let par = params()?;
        let key = vk()?;
        let dom = domain()?;
        let tabs = cq::tables(&par)?;
        Ok(Self {
            par,
            key,
            tabs,
            dom,
        })
    }
    fn check(&self, q: &[u8], ans: &[u8], proof: &[u8]) -> Result<[f64; 2]> {
        ensure!(proof.len() > cq::BYTES + 32 * QC && proof.len() < 1024 * 1024);
        let (hp, body) = proof.split_at(proof.len() - cq::BYTES);
        let now = Instant::now();
        verify(&self.par, &self.key, self.dom, q, ans, hp)?;
        let h = now.elapsed().as_secs_f64();
        let now = Instant::now();
        cq::verify(self.dom, hp, body, &self.par, &self.tabs)?;
        Ok([h, now.elapsed().as_secs_f64()])
    }
}
fn output(name: String, b: &[u8]) -> Result<()> {
    File::create_new(name)?.write_all(b)?;
    Ok(())
}
pub fn detached(args: &[String]) -> Result<()> {
    ensure!(args.len() == 3);
    let ctx = Context::load()?;
    ctx.check(
        &fs::read(&args[0])?,
        &fs::read(&args[1])?,
        &fs::read(&args[2])?,
    )?;
    println!("verified");
    Ok(())
}
pub fn panel(mode: &str, dest: &str, ids: &[String]) -> Result<()> {
    ensure!(!ids.is_empty());
    let clock = Instant::now();
    let ctx = Context::load()?;
    let mut privates = None;
    if mode == "prove" {
        let pk = pk(&ctx.par, ctx.key.clone())?;
        let g = Graph::load()?;
        let secrets = cq::secrets()?;
        privates = Some((pk, g, secrets));
    }
    let prep = clock.elapsed().as_secs_f64();
    println!(
        "{}",
        json!({"mode":mode,"preparation_s":prep,"workers":rayon::current_num_threads(),"context":format!("{:?}",ctx.dom)})
    );
    for i in ids {
        let id = i.parse::<usize>()?;
        ensure!(id < 10000);
        let base = format!("{dest}/{id}");
        let q = fs::read(format!("{base}.query"))?;
        ensure!(q.len() == D);
        if let Some((pk, g, sk)) = &privates {
            let start = Instant::now();
            let tr = g.search(&q, true).1.unwrap();
            let trace = start.elapsed().as_secs_f64();
            let now = Instant::now();
            let (mut proof, pad) = prove(&ctx.par, pk, ctx.dom, &tr)?;
            let halo = now.elapsed().as_secs_f64();
            let split = proof.len();
            let mut cqtime = [0.; 3];
            let mut ns = [0; 3];
            let mut loads = Vec::new();
            for t in 0..3 {
                let now = Instant::now();
                let mut log = cq::Accounting::default();
                let cq = cq::prove(
                    t,
                    ctx.dom,
                    &proof[..split],
                    &tr,
                    &pad,
                    &ctx.par,
                    &ctx.tabs[t],
                    &sk[t],
                    &mut log,
                )?;
                proof.extend(cq);
                cqtime[t] = now.elapsed().as_secs_f64();
                ns[t] = tr.requests[t].len();
                loads.push(json!({"rows":log.distinct_rows,"points":log.points,"read_s":log.read_s,"decode_s":log.decode_s,"quotient_s":log.quotient_s}));
            }
            let now = Instant::now();
            output(format!("{base}.answer"), &tr.answers)?;
            output(format!("{base}.proof"), &proof)?;
            let io = now.elapsed().as_secs_f64();
            let n = proof.len();
            let a = tr.answers.len();
            drop(tr);
            drop(proof);
            drop(pad);
            let online = start.elapsed().as_secs_f64();
            println!(
                "{}",
                json!({"id":id,"online_s":online,"trace_s":trace,"halo_s":halo,"embedding_s":cqtime[0],"upper_s":cqtime[1],"bottom_s":cqtime[2],"write_s":io,"residual_s":online-trace-halo-cqtime.iter().sum::<f64>()-io,"requests":ns,"cache":loads,"halo_bytes":split,"proof_bytes":n,"answer_bytes":a})
            );
        } else {
            let ans = fs::read(format!("{base}.answer"))?;
            let proof = fs::read(format!("{base}.proof"))?;
            let now = Instant::now();
            let times = ctx.check(&q, &ans, &proof)?;
            println!(
                "{}",
                json!({"id":id,"verify_s":now.elapsed().as_secs_f64(),"halo_s":times[0],"cq_s":times[1],"verified":true})
            );
            if mode == "negative" {
                let bad = |query: &[u8], result: &[u8], pf: &[u8]| -> Result<()> {
                    ensure!(
                        ctx.check(query, result, pf).is_err(),
                        "invalid proof passed"
                    );
                    Ok(())
                };
                let mut altered = q.clone();
                altered[0] ^= 1;
                bad(&altered, &ans, &proof)?;
                for j in [0, 4, ans.len() - 1] {
                    let mut x = ans.clone();
                    x[j] ^= 1;
                    bad(&q, &x, &proof)?;
                }
                let mut dup = ans.clone();
                dup.copy_within(0..4, D + 4);
                bad(&q, &dup, &proof)?;
                let mut swap = ans.clone();
                swap[..2 * (D + 4)].rotate_left(D + 4);
                bad(&q, &swap, &proof)?;
                let mut change = proof.clone();
                change[20] ^= 1;
                bad(&q, &ans, &change)?;
                let mut add = proof.clone();
                add.push(0);
                bad(&q, &ans, &add)?;
                bad(&q, &ans, &proof[..proof.len() - 1])?;
                let n = proof.len() - cq::BYTES;
                let (hp, cq) = proof.split_at(n);
                for j in 0..30 {
                    let mut x = cq.to_vec();
                    let dest = 32 * j;
                    if j % 10 == 9 {
                        x[dest..dest + 32].copy_from_slice(&F::ONE.to_repr())
                    } else {
                        x[dest..dest + 32].copy_from_slice(P::generator().to_bytes().as_ref())
                    }
                    ensure!(
                        cq::verify(ctx.dom, hp, &x, &ctx.par, &ctx.tabs).is_err(),
                        "CQ component {j}"
                    );
                }
                for col in [0, EDGE, BOT] {
                    let mut other = hp.to_vec();
                    other[32 * col..32 * col + 32]
                        .copy_from_slice(P::generator().to_bytes().as_ref());
                    ensure!(cq::verify(ctx.dom, &other, cq, &ctx.par, &ctx.tabs).is_err());
                }
                ensure!(cq::verify(ctx.dom + F::ONE, hp, cq, &ctx.par, &ctx.tabs).is_err());
                println!(
                    "{}",
                    json!({"id":id,"rejected":43,"public_and_framing":9,"cq_elements":30,"advice_changes":3,"context_change":1})
                );
            }
        }
    }
    Ok(())
}
