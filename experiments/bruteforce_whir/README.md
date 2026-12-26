# Bruteforce-WHIR

Bruteforce-WHIR is the exhaustive baseline for the [SIFT1M top-100 panel](../../data/top100/protocol.json). It checks all 1,000,000 vectors with the same registered database and public answers as Moment-WHIR. Each position $i$ is its own interval $[i,i+1)$. There is no pruning, tree traversal, moment test or query-dependent interval selection.

## Run

Follow the [host setup](../../README.md#quick-start) and run these commands at the repository root. Either Bruteforce-WHIR or Moment-WHIR can create the shared registration first.

```bash
python bench.py prepare bruteforce
python bench.py run bruteforce --panel
python bench.py test bruteforce "$(ls -td runs/bruteforce-* | head -1)/6194.bin"
```

Omit `--panel` for just query 6194. Each request writes a statement, proof packet, timing record and independent verification result under `runs/`. The test suite needs a valid 6194 packet from this registration. The Rust binary `bruteforce-whir` uses the [same Cargo package and dependency lock](../../moment_whir/lookup/Cargo.toml) as Moment-WHIR. A separate transcript domain and proof profile distinguish the two protocols.

## What the prover checks

1. **Retrieve and authenticate the answers.** [Search](src/search.rs) computes all squared distances with integer arithmetic. Each chunk contributes its best 100 rows, ordered by distance with original ID as the tie breaker. A global top-100 row must be among its own chunk's best 100. The service selects the final 100 and sends them in increasing original ID order. The [answer verifier](../../moment_whir/src/database.rs) authenticates their IDs and vectors with a salted Merkle multiproof and checks distinctness.
2. **Define the cutoff.** The verifier derives $T$ as the maximum returned squared distance and $h$ as the number of returned rows strictly below $T$. For every registered position, define $g_i=\lVert x_i-q\rVert^2-T$. The signed gap is negative exactly when the point is strictly closer than the cutoff.
3. **Check every singleton.** The [witness](src/layout.rs) represents $g_i+2^{23}=a_i+4096b_i$ with two 12-bit digits. Even the full byte-coordinate distance bound $128\cdot255^2$ is below $2^{23}$. The shared registration also checks the tighter SIFT gap bound needed by the authentication argument. A negative gap has $b_i<2048$. A tie has $b_i=2048$ and $a_i=0$.
4. **Prove the count.** A masked Reed–Solomon commitment fixes both digit columns and their two private frequency tables before the lookup challenges. For each digit column $d$ and its table $H$, a separate random pole $z$ gives the check

   $$\sum_{i=0}^{N-1}\frac{1}{z-d_i}=\sum_{v=0}^{4095}\frac{H[v]}{z-v}.$$

   A [masked quadratic sumcheck](../whir_common/quadratic.rs) checks all $2N$ reciprocal products. The [linear relation](src/linear.rs) enforces the histogram equations and $\sum_{v=0}^{2047}H_b[v]=h$.
5. **Bind positions to the database.** At a fresh random multilinear evaluation point, the reconstructed gap column must agree with a projection of the registered database for this query and cutoff. The shared [Artemis-style argument](../../moment_whir/lookup/src/artemis.rs) links the projection to blinded Ristretto commitments. A [hiding WHIR proof](src/protocol.rs) binds that check, the early commitment, the sumcheck terminal values and the range and count equations to the same witness.

The verifier has authenticated $h$ strictly closer returned rows. The complete database contains exactly $h$ such rows, so every omitted row has distance squared at least $T$. Any valid choice among cutoff ties satisfies the statement. The benchmark additionally requires a byte-for-byte match to the frozen public answers.

## Work and assumptions

- Coverage follows from fixed positions $0$ through $999{,}999$. All rows, including the returned rows, contribute once to each digit histogram. The padded row domain has $2^{20}$ positions. Its extra positions contribute nothing to the count. The complete WHIR witness has $2^{23}$ base-field elements including reciprocals, projections and masks.
- The full scan and top-100 selection are part of the online time under `times.route`. Commitment and opening costs also scale with the row count. The default verifier evaluates the linear relation symbolically. The tests cross-check it against a dense verifier.
- The 13,396-byte public statement contains the two historical context digests, query, $k$ and answers. A fixed 624 KiB proof frame follows. The verifier also needs the previously pinned registration key. Key generation and registration are offline.
- Trusted registration binds the original answer tree, the row permutation and the ordered commitments to the same data. The two-means order is reused solely for registration compatibility. Correctness of registration remains an assumption. The [Moment-WHIR argument](../../moment_whir/lookup/ARGUMENT.md) explains the shared building blocks. This singleton profile is a research implementation without an independent security audit.
