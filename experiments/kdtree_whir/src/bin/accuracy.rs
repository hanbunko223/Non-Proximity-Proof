//! Separate native accuracy pass. No proof timings are taken here.
#[allow(dead_code)]
#[path = "../index.rs"]
mod index;
#[path = "../search.rs"]
mod search;
use index::*;
use std::{
    fs,
    io::{BufWriter, Write},
    path::Path,
};
fn main() {
    let db = original();
    let idx = Index::read(Path::new("private"), &db);
    idx.audit(&db);
    let qs = fs::read("private/queries.bin").unwrap();
    assert_eq!(qs.len(), 128 * 10000);
    let mut out = BufWriter::new(fs::File::create_new("results/native.jsonl").unwrap());
    for (i, q) in qs.chunks_exact(128).enumerate() {
        let c = idx.search(q);
        writeln!(
            out,
            "{}",
            serde_json::json!({"id":i,"metrics":c.stats,"ids":c.answers})
        )
        .unwrap();
        if i % 500 == 0 {
            out.flush().unwrap();
            eprintln!("query {i}, records {}", c.stats.records);
        }
    }
}
