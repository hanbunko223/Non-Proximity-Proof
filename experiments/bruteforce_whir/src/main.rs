//! One authenticated comparison per database row. This binary shares the
//! enrolled generators, answer tree and hiding WHIR implementation with Moment.
include!("../../../moment_whir/lookup/src/backend.rs");

const PROFILE: &str = "6443-2-6-468/bruteforce-23/biased24-v1-120";

#[path = "../../../moment_whir/lookup/src/artemis.rs"]
mod artemis;
#[allow(dead_code)]
#[path = "../../../moment_whir/src/database.rs"]
mod database;
mod layout;
use layout::{GAP as GAP_BOUND, LOG as WITNESS_LOG};
mod linear;
mod protocol;
#[path = "../../whir_common/quadratic.rs"]
mod quadratic;
mod search;
#[path = "../../whir_common/seed.rs"]
mod seed;
