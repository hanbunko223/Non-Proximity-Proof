# Timing boundary: query and member unknown during preprocessing

The database is committed before the verifier chooses the query. Neither the query nor its selected nearby member may be used to prepare a special-case witness during preprocessing.

Before the query, the prover may prepare the full database representation (all prime representatives/product or the full Merkle tree), database commitment, circuit setup, proving keys, and query-independent circuit caches. Keys and database data may be loaded into a persistent prover process.

After the query arrives, the prover searches for a nearby vector, prepares that member's authentication witness, generates the combined proof (including circuit witness generation), and serializes the response. Verifier execution is not part of the prover's response latency. Network delivery depends on deployment and has not been measured.

## Correct accounting of the existing measurements

| Component | CPSNARK | Flock |
|---|---:|---:|
| Database/circuit preparation independent of query | 31.213318 s | 2.351313 s |
| Additional checked key loading before query | 79.363566 s | included above |
| **Sum of measured pre-query work** | **110.576885 s** | **2.351313 s** |
| Search after query | 0.004796 s | 0.004653 s |
| Prepare selected member's authentication witness after query | 18.652965 s | 0.00000225 s |
| Generate proof with that witness | 0.607413 s | 0.353663 s |
| Serialize proof | 0.00004042 s | 0.00007858 s |
| **Estimated query response computation** | **19.265215 s** | **0.358397 s** |

These totals are sums of separately measured components, not a new end-to-end benchmark. They exclude input/cache disk I/O, uninstrumented glue work, and network transfer. Initial setup/input parsing was not fully instrumented as a query-independent phase. Both estimates are for the measured 100,000-row database and selected benchmark query, not an average over all queries.

The earlier 0.607-second CPSNARK number is proof generation given an already prepared RSA membership witness. It is not the full online response time in this protocol. The selected RSA witness was prepared using the selected member and must therefore be charged online: approximately 18.653 seconds with the current routine. In Flock, the full Merkle tree is query independent, and extracting the selected member's path online takes approximately 2.25 microseconds.

Unknown member identity does not forbid preprocessing authentication witnesses for *all* database members. However, the present CPSNARK implementation only prepared the selected member's witness; it did not implement or benchmark an all-members witness cache. No such cache is assumed in this accounting.

Flock remains the non-zero-knowledge baseline. The protocol implementations and original raw timing files have not been changed by this accounting correction.
