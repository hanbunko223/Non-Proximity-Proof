include!("backend.rs");
const K: usize = 32768;
const PROFILE: &str = "6442-2-6-468/lookup-21/ranges-v4-120";
mod artemis;
#[allow(dead_code)]
#[path = "../../src/database.rs"]
mod database;
mod gates;
mod linear;
mod moment;
use moment::{GAP as GAP_BOUND, LOG as WITNESS_LOG};
mod protocol;
mod seed;
