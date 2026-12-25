use super::*;
use crate::{circuit::Search, trace::*};
use halo2::halo2curves::ff::FromUniformBytes;
use halo2::{
    plonk::{create_proof, keygen_pk, keygen_vk, verify_proof, ProvingKey, VerifyingKey},
    poly::kzg::{
        commitment::{KZGCommitmentScheme, ParamsKZG},
        multiopen::{ProverSHPLONK, VerifierSHPLONK},
        strategy::SingleStrategy,
    },
    transcript::{
        Blake2bRead, Blake2bWrite, Challenge255, Transcript, TranscriptReadBuffer,
        TranscriptWriterBuffer,
    },
    SerdeFormat,
};
use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};
pub type Par = ParamsKZG<Bn256>;
pub fn params() -> Result<Par> {
    Ok(Par::read_custom(
        &mut BufReader::new(File::open(pubpath("params"))?),
        SerdeFormat::RawBytes,
    )?)
}
pub fn vk() -> Result<VerifyingKey<P>> {
    Ok(VerifyingKey::read::<_, Search>(
        &mut BufReader::new(File::open(pubpath("halo.vk"))?),
        SerdeFormat::Processed,
    )?)
}
pub fn keygen() -> Result<()> {
    let now = Instant::now();
    let par = params()?;
    let key = keygen_vk(&par, &Search(None))?;
    let mut f = File::create_new(path("halo.vk"))?;
    key.write(&mut f, SerdeFormat::Processed)?;
    println!(
        "{}",
        json!({"keygen_vk":now.elapsed().as_secs_f64(),"blinding":key.cs().blinding_factors(),"degree":key.cs().degree(),"columns":ADVICE+2})
    );
    Ok(())
}
pub fn pk(par: &Par, key: VerifyingKey<P>) -> Result<ProvingKey<P>> {
    Ok(keygen_pk(par, key, &Search(None))?)
}
pub fn domain() -> Result<F> {
    let mut h = blake2b_simd::Params::new().to_state();
    h.update(b"Atlas-fidelity-SIFT1M-100-v2");
    for name in ["params", "tables.vk", "halo.vk"] {
        h.update(&fs::read(pubpath(name))?);
    }
    Ok(F::from_uniform_bytes(h.finalize().as_array()))
}
// Reconstruct the exact blinding cells inserted by halo2-axiom 0.5.3
// run_phase1_synthesis. Fresh per-proof private coins stay in memory.
pub fn prove(par: &Par, key: &ProvingKey<P>, dom: F, tr: &Trace) -> Result<(Vec<u8>, Vec<Vec<F>>)> {
    let instance = public(&tr.query, &tr.answers)?;
    let mut transcript = Blake2bWrite::<_, _, Challenge255<P>>::init(Vec::new());
    transcript.common_scalar(dom)?;
    let mut coins = ChaCha20Rng::from_rng(OsRng)?;
    create_proof::<KZGCommitmentScheme<Bn256>, ProverSHPLONK<Bn256>, _, _, _, _>(
        par,
        key,
        &[Search(Some(tr))],
        &[&[&instance]],
        coins.clone(),
        &mut transcript,
    )?;
    let pad = key.get_vk().cs().blinding_factors() + 1;
    let tails = (0..QC)
        .map(|_| (0..pad).map(|_| F::random(&mut coins)).collect())
        .collect();
    Ok((transcript.finalize(), tails))
}
pub fn verify(
    par: &Par,
    key: &VerifyingKey<P>,
    dom: F,
    query: &[u8],
    ans: &[u8],
    proof: &[u8],
) -> Result<()> {
    let instance = public(query, ans)?;
    let mut input = proof;
    let mut transcript = Blake2bRead::<_, _, Challenge255<P>>::init(&mut input);
    transcript.common_scalar(dom)?;
    verify_proof::<KZGCommitmentScheme<Bn256>, VerifierSHPLONK<Bn256>, _, _, _>(
        par,
        key,
        SingleStrategy::new(par),
        &[&[&instance]],
        &mut transcript,
    )?;
    ensure!(input.is_empty(), "trailing Halo2 bytes");
    Ok(())
}
pub fn smoke() -> Result<()> {
    let now = Instant::now();
    let par = params()?;
    let pk = pk(&par, vk()?)?;
    let dom = domain()?;
    let q = data("queries")?;
    let g = Graph::load()?;
    let tr = g.search(&q[D * 6194..D * 6195], true).1.unwrap();
    drop(g);
    println!("prepared in {:?}", now.elapsed());
    let now = Instant::now();
    let (proof, _) = prove(&par, &pk, dom, &tr)?;
    println!("Halo2 alone {:?} {} bytes", now.elapsed(), proof.len());
    let now = Instant::now();
    verify(&par, pk.get_vk(), dom, &tr.query, &tr.answers, &proof)?;
    println!("Halo2 verified {:?}", now.elapsed());
    Ok(())
}
