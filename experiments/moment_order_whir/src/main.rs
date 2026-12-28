include!("backend.rs");
#[cfg(feature = "gist")]
const DIM: usize = 960;
#[cfg(not(feature = "gist"))]
const DIM: usize = 128;
#[cfg(feature = "large")]
const LGK: usize = 17;
#[cfg(all(feature = "medium", not(feature = "large")))]
const LGK: usize = 16;
#[cfg(not(any(feature = "medium", feature = "large")))]
const LGK: usize = 15;
const K: usize = 1 << LGK;
// Separate transcript domains even where different layouts share a WHIR size.
#[cfg(feature = "compact")]
const PROFILE: &str = match LGK {
    16 => "6442-2-6-468/compact-v1/groups-2x5/lookup-21/ranges-v4-120",
    17 => "6443-2-6-468/compact-v1/groups-2x5/lookup-22/ranges-v4-120",
    _ => panic!("compact requires medium or large"),
};
#[cfg(not(feature = "compact"))]
const PROFILE: &str = match LGK {
    15 => "6442-2-6-468/lookup-21/ranges-v4-120",
    16 => "6443-2-6-468/lookup-22/ranges-v4-120",
    17 => "6443-2-6-468/lookup-23/ranges-v4-120",
    _ => panic!("unsupported capacity"),
};
mod artemis;
#[allow(dead_code)]
mod database;
mod gates;
mod linear;
mod moment;
#[cfg(feature = "compact")]
mod packed;
use moment::{GAP as GAP_BOUND, LOG as WITNESS_LOG};
mod protocol;
mod seed;
