use rayon::prelude::*;
#[allow(dead_code)]
#[path = "../transform.rs"]
mod transform;
// Separate native accuracy pass. No proof timings are taken here.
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
    let idx = Index::read(Path::new("private"), &db, false);
    idx.audit(&db);
    let qs = fs::read("private/queries.bin").unwrap();
    assert_eq!(qs.len(), 128 * 10000);

    let mut out = BufWriter::new(fs::File::create_new("results/native.jsonl").unwrap());
    let limit = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(10000);
    for (j, chunk) in qs[..limit * 128].chunks(128 * 128).enumerate() {
        let results: Vec<_> = chunk
            .par_chunks(128)
            .enumerate()
            .map(|(i, q)| {
                let c = idx.search(q, false);
                idx.audit_cover(&c, q);
                serde_json::json!({"id":128*j+i,"metrics":c.stats,"ids":c.answers})
            })
            .collect();
        for v in results {
            writeln!(out, "{}", v).unwrap();
        }
        out.flush().unwrap();
        if j % 4 == 0 {
            eprintln!("Checked through chunk {j}");
        }
    }
}
