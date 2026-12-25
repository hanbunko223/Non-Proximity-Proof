# Moment-WHIR v3 cryptographic review

16 December 2026 · Default and compact · Exact SIFT1M top-100 · Trusted enrollment

**Decision.** Keep the existing v3 artifacts as the research reference. Claim conditional soundness and successful-response privacy in the models stated below. Defer a production zero-knowledge claim and the lookup migration. This is an internal proof review, with a second implementation of the transcript schedule. An independent external audit has not taken place.

This addendum analyzes [the v3 protocol](../SECURITY.md). The earlier [integer theorem](../Moment.lean) is unchanged. All changes for the review are confined to this directory and local build scratch space. The active verifier, prover, enrollment, datasets, old proofs and benchmarks were left intact.

| Question | Result | What remains conditional |
|---|---|---|
| Do challenge bytes follow the expected order? | The second implementation matched all 80 accepted packet traces and reconstructed all eleven application target components. | The Rust decoder, initial domain separator and verification of the group and final linear identities still have a trusted software boundary. |
| Can we account for offline trials? | Section 2 gives a forward exposure argument for the exact v3 hash schedule in a classical random oracle, with explicit loss terms. | The underlying ideal WHIR and application bounds, the chosen hash budget, and the random-oracle idealization. |
| Is online algebraicity necessary? | Section 3 gives two alternatives. The original is efficient under an explicit online algebraic interface. The second uses a new, much looser classical rewinding reduction to a generator relation. | Resistance to relations in the actual derived generator ensemble. The second argument needs a resettable classical prover in the proof and a very large reduction budget. |
| Can a simulator handle the entire public view? | Section 4 constructs a stateful simulator in the programmable random-oracle model and accounts for opening correlations. | Honest private setup, fresh coins, an appropriate scheduler model, successful requests, and a consistent starting history. No unconditional or perfect zero-knowledge statement for the deployed binary. |

## 1. What was reviewed

Let \(p=2^{64}-2^{32}+1\), \(E=\mathbb F_{p^3}\), \(Q=p^3\), \(\ell=2^{252}+27742317777372353535851937790883648493\), \(G=2^{256}\). The extension representation satisfies \(X^3=X+1\). The verifier knows the enrolled verification key and the program/profile. It sees the public tuple \((C_D,C_F,q,100,S)\) and one proof. The roots alone do not establish the relationship between the answer tree, ordered commitments and the database. The registrar must certify the permutation, committed contents and gap bound. The claim allows arbitrary boundary ties. It is conditional on the public statement being the intended one.

The verifier accepts a fixed-capacity packet. The proof contains salts and a multiproof for the 100 public records, two ephemeral commitment layers, group messages, two masked application sumchecks and a hiding WHIR proof. It contains no clear interval list. Any confidentiality assertion must cover these **actual internal fields**, including proof-of-work nonces.

### Evidence and limits

trace.py creates an isolated copy of the Rust application in a temporary directory. It adds logging to the hash function, exposes only a decoded *public* proof to the checker after verification, and runs the ordinary verification logic with the pinned public key. The prover is never invoked. The second computation uses Python integers, SHA-256, an independent cubic extension implementation, the frozen statements and verifier-side public fields. It checks the initial domain separator against one pinned fingerprint per profile. It does not independently derive that constant from the WHIR configuration.

The second computation reconstructs the following.

* Original answer leaf and path hashes, stable openings across packets, early salted openings, the sampled early row combination and the five masked scalar terms.
* Every tag-10 input and every digest of tags 10, 40, 41, 61–67, 70 and 103–104 that participates in challenge generation. The count omits fixed generator derivation and ordinary Merkle hash calls.
* Both gate transcripts, omitted linear coefficients, twelve plus two group scalar draws, 2,715 projection hash blocks per proof, all four incoming WHIR targets, field and position sampling, each switch and each work condition.
* All source and mask opening paths, the terminal reveal digest and all paired fresh/carried evaluation identities. The non-power-of-two reveal tree pads each odd layer with a zero digest before compressing. Filling the entire bottom layer to the next power of two would produce a different root.

| Observed quantity | Default | Compact |
|---|---:|---:|
| Previously generated v3 packets accepted | 40 | 40 |
| Distinct nonempty absorption stages per packet | 76 | 76 |
| Tag-10 hashes per packet, including refills | 253–254 | 231 |
| Recorded challenge-related digests matched | 120,656 | 119,760 |
| Paired terminal equalities checked | 15,040 | 11,120 |
| Repeated WHIR position draws discarded | 23 | 3 |
| Work checks per proof | 3 | 7 |

The 8,000 answer occurrences represent 999 different IDs. Every repeat had the same row and salt. The 80 hashes of the challenge transcripts are retained in checked-transcripts.json. See accounting.json for totals. Packet checking establishes conformance on these examples. It cannot establish security for every prover. The interpreter uses the Rust proof parser and group verification, and leaves the deferred witness covector and last WHIR dot product to the original verifier. It independently computes the scalar target entering that last check. It is not an independent implementation of the entire verifier.

### Byte schedule

The application, group branch, [WHIR verifier](../../../third_party/plonky3/whir/src/pcs/zk/verifier/mod.rs) and [sumcheck handoff](../../../third_party/plonky3/sumcheck/src/zk/verifier.rs) define the following grammar. Write \(H_t(s)=\mathrm{SHA256}(\mathrm{byte}(t)\parallel s)\). A base element is a canonical eight-byte little-endian word. An extension element is three such words. A cap here is exactly one 32-byte digest. The three `bind_bytes` calls expand a digest to 32 base words. All other challenge observations have profile-determined lengths. The size column includes the previous 32-byte chaining value where applicable and excludes the SHA domain byte.

| Trigger for fresh randomness | Tag-10 input bytes | Consecutive draws before the next observation |
|---|---:|---|
| Version, profile, roots, public tuple, domain pattern and expanded \(H_{104}\) of early root | 14,798 / 14,863 | Walk point |
| Main cap | 64 | 192 draws of 16-bit early indices with replacement |
| Expanded \(H_{103}\) of serialized early response | 288 | Two batching points then two extension elements for the group seed |
| Expanded \(H_{70}\) of the full 5,128-byte group proof | 288 | Projection combination and six gate coins |
| Quadratic total and first message, then 21 more messages | 104, then 80 | One point each |
| Quadratic terminals, cubic total and first message, then 19 more messages | 176, then 104 | One point each |
| Three cubic terminals | 104 | Eleven linear batching coefficients |
| Current public scalar, mask cap, mask sum | 112 | One combination per batch, four batches |
| Three round coefficients, optionally a nonce | 104 or 112 | One point per round, 17 rounds total |
| New source cap and switch cap | 96 | One out-of-domain point per switch |
| Out-of-domain answer and nonce | 64 | Work bits, one base checkpoint, distinct positions and a combination point |
| Four fresh caps and terminal scalar | 184 | Terminal combination \(\gamma\) |
| Commitment to all blinded messages and coins | 64 | Source positions and three equal-height batch position sets |

There are 76 stages including the initial hash. The [buffered challenger](../../../third_party/plonky3/challenger/src/hash_challenger.rs) consumes each 32-byte hash in reverse byte order, retaining the original digest as the chaining value. Empty-buffer refills use \(H_{10}(h)\) with a 32-byte input. Any observation discards leftover bytes. [The sampler](../../../third_party/plonky3/challenger/src/serializing_challenger.rs) uses whole words and rejects words at least \(p\) for a field draw. A position or work check consumes a full word and keeps low bits. The three switch work levels are 12, 11, 11 for default and 12, 11, 12 for compact. Compact additionally uses one bit for each of the last four inner sumcheck rounds. There is no final work check. The unused witness must be zero.

The group seed uses \(H_{61}\) of the fixed group domain and six canonical field words. \(H_{62}\) absorbs the seed digest, five masks and five announcements. \(H_{64}\) absorbs the preceding digest and ten responses. The ranks use \(H_{63}(h\parallel j_{8}\parallel b_{32})\) with one-byte test index and little-endian block index. \(H_{65}\) absorbs the five integers, \(H_{66}\) absorbs twelve successive batches of ten cross terms, and \(H_{67}\) absorbs the five last announcements. Each scalar at 62, 66 or 67 comes from \(H_{40}\parallel H_{41}\) on the fixed group domain and the corresponding state, interpreted little-endian modulo \(\ell\). The generators use eight-byte indices where scalar draws use 32-byte states. \(H_{70}\) binds the branch back into the main chain, including the final responses.

Three binding details matter.

1. The intended statement precedes all coins. The answer path itself is verified against the fixed answer root. The predicate uses only the authenticated statement. It never uses unbound answer-path bytes to choose a gate or a target.
2. The switch combination is drawn without a new observation of the queried rows. Their locations are fixed by the previous coins and their contents must already be fixed by the old root. The proof of this step therefore needs commitment binding **at the time the root was supplied**.
3. The incoming sumcheck scalar is observed in `verify_claim`. The application uses `verify_relation` directly. There is no extra point-batching challenge from the different `verify` interface. Omitting these details changes the challenge stream.

## 2. Concrete Fiat–Shamir schedule, classical random-oracle analysis

### Statement of the result

Let \(U\) bound ordinary hash queries in the adversary's entire run, including previous sessions on which it relies and completion by the public verifier. Allow any interleaving of offline branches. Charge a final verifier evaluation even for values that the prover never requested. Count a repeated call conservatively. Count the work of the registration separately. A bound on accepted user requests alone is insufficient.

We analyze a classical random function on byte strings, with the exact domains and lengths just described. The adversary has ordinary classical read access. It may choose statements adaptively. The registrar is honest. Take the ideal combinatorial analysis of [Sections 3–6 of the reference](../SECURITY.md) as a premise, including the quantitative same-set list theorem, the exact field arithmetic, the linear verifier map and the list sizes of this profile. This review concerns the compilation and group step, not an independent proof of that external coding theorem. Neither projection nor sumcheck reasoning assumes a uniquely extractable WHIR message.

We use the method of charging a first false-to-true transition at a fresh oracle move. See [Block et al., Theorem 3.15](https://eprint.iacr.org/2023/1071.pdf#page=25) for the general BCS analysis. Its constants cannot just be reused for a custom incremental hash, nested branch, prepublished commitments and extra challenges. The following is a separate conservative accounting for v3.

Put \(R=4096U+2^{23}\). Define
\[
 D(U)=\frac{64(R+1)^2}{2^{256}}
       +\frac{(R+1)^2}{p^6}
       +\frac{U}{2^{774}}
       +14U\left(\frac1\ell+\frac{\ell}{2^{512}}\right).
\]
An upper bound, clipped to one, **in the online algebraic model of Section 3**, is
\[
 \Pr[\text{false acceptance}]
 \ \le\ U\,2^{-135}+D(U)+\operatorname{Adv}_{\rm rel}(\mathcal R_{\rm online}).
 \tag{1}
\]
The online representation interface is a model restriction. An unrestricted prover is not known to satisfy it. Section 3 gives a different, less efficient conditional bound without that interface. These are classical ROM statements about a faithfully implemented protocol. Substituting fixed SHA-256, changing the installation or treating the trusted registration as a proof is outside the reduction. Prior valid traffic supplied for free as arbitrary oracle-dependent advice is also outside it.

### Oracle schedule lemma

Use lazy independent outputs for previously unseen byte strings. Internally, the proof is free to draw a set of *as yet unseen* values as a block before releasing the first result in that block. Retain every such assignment. Reveal each value to the prover only when the prover actually requests it. A repeated query cannot resample an assigned value.

**Reference slots.** Record each 32-byte digest output and each slot that may later require a specific digest. They include hash-chain parents, group states, caps, the three digest expansions after decoding, early-root references, binary hash children, registered roots, default zero and the fixed initial prefix. We record even an unconnected parent reference at its first query. On these fixed layouts the number of such slots is less than 32 per assignment plus setup constants. A chain input has a single parent and at most four caps, or a single expanded digest. A node has at most two children. An input at tag 61 referencing six field words is counted separately. Leaf values are data, not new tree pointers. An apparent reference embedded in arbitrary data has no role until it occurs in a recognized position. Domains that are used as public constants can be preloaded. Include their oracle calls in the accounting.

Charge a new digest hitting an earlier required value, including reuse of an output for a distinct input. Existing consistent dependencies and repeated identical queries do not incur a failure. The first term in \(D(U)\) covers the union with slack. The static allowance \(2^{23}\) covers the two original trees of fewer than \(2^{21}\) nodes each, the original per-row hashes, generator inputs, fixed public context and key hashes. The 31,605 registered point computations are group operations. If further setup or traffic populates this oracle, count those calls as well. Treat externally fixed database and forest identifiers as public context, not random authority to enroll new values.

**Freeze a root.** At commitment time trace known preimages only, at the prescribed height and width. An unresolved edge or wrongly typed opening is unavailable. Any future valid resolution of a missing edge requires a hit to a fixed digest, charged above. For mathematical list tests complete unavailable positions arbitrarily and consistently. The actual accepting openings must agree with this completion. This supplies the immutable vectors needed in the early distance and WHIR list arguments. The same reasoning applies to the terminal digest, whose whole coefficient vector must be supplied. This is a conceptual completion. Neither an exponential list computation nor an opening oracle is required from the reduction. It only needs to mark prefixes and first uses.

**Expose one main move.** The first input is recognized by magic bytes, length, canonical fields and fixed profile. Every other nonempty move uses the previous digest followed by a fixed-format observation. Refills have no suffix. Therefore, barring the slot event, a matching path has a unique preceding role and schedule. Index lists, rejection loops and consumption offsets follow deterministically from already assigned outputs. A digest from the middle of a refill run is not an observation boundary. As soon as a new nonempty input with an eligible parent occurs, draw its entire no-observation stream up to the next observation, including the necessary refills. A prequeried future refill would require predicting its parent digest. The first valid use of a previously unlinked chain query also requires such a prediction. Never restart a block at a different offset.

The longest stream needs at most 192 *successful* words. The early stream consumes exactly 192. The longest switch needs \(1+1+148+3=153\). The final stream needs at most \(40+3\cdot48=184\). Word rejection or a repeated-index draw has conditional probability at most \(1/64\) for either profile. With 384 raw words a failure to obtain 192 successes implies at least 193 rejected positions. A union over subsets gives \(2^{384}/64^{193}=2^{-774}\) per attempted move. This proof-only cutoff is not a software limit. Up to this event a move uses at most 96 hash blocks. At a switch the checkpoint and distinct-site draws precede the combination. Condition on their realized prefix. The remaining fresh bytes are still independent. Exactly the same argument applies to nonzero work checks followed by challenge draws. Choosing between multiple successful work attempts is included in \(U\). No grinding credit is subtracted.

**Crossing the branch.** The 48-byte group seed is not a 32-byte hash pointer. At the early-response move, expose the two batching points and then the six independent field words for the seed together. Record the \(H_{61}\) call immediately. A previously guessed seed or an identical seed obtained from another fresh move costs at most \((R+1)^2/p^6\). Group states link in the forward direction as above. At a first 62, 66 or 67 assignment, instantiate both wide-scalar hash outputs before any continuation. At 64 instantiate all 2,715 independent blocks, even if the prover asks only for selected entries. An earlier query for an expansion at an unissued state is charged to digest prediction. The 40/41 inputs for fixed generators have the wrong length to be a challenge input. Reducing 512 independent bits incurs statistical distance at most \(\ell/2^{512}\). Discarding a zero coin costs at most another \(1/\ell\) in the uniform hybrid. Each transcript has 14 scalar roles.

**Rejoining the main chain.** The prover is free to hash the serialization under tag 70 *before* evaluating any of the group equations. At the first weight-generating tag-10 move, either the tag-70 preimage is known or a subsequent acceptance needs a predicted digest. For a known preimage, decode its unique group proof, then finish assigning the associated 61–67 and expansion calls in verifier order **before** assigning the main random weights. Already assigned outputs are kept. The completing operation only needs the public proof bytes and the parent seed. It does not query the main weights. Thus ranks, mask integers, public residuals and the complete group history are fixed at that point. This step also applies when a prover directly supplied a final packet with unqueried hash inputs. Treat tags 103 and 104 analogously. For later switch rows the frozen Merkle contents suffice, even when the prover waits to supply the paths.

Each ordinary query can create at most one new attempt at a given role. Expanding a single association requires at most 96 main hashes, 2,715 rank blocks, 28 scalar hashes, 12 fold states and a constant number of other states. No virtual refill starts a further nonempty main stage, and group expansion never requests an outer challenge. The allowance of 4,096 assignments per ordinary query covers these cases. Program-order independence requires this eager exposure argument. A proof that only counted the final successful transcript would miss offline choices.

**Charging errors.** Analyze the ideal fresh tapes before pruning any unfavorable continuations. Never assume uniformity after conditioning on acceptance. At each ordinary activation the list, prior residuals and messages required for the next coin are fixed, with the two exceptions handled explicitly above, the rank branch and the no-observation position/combination draws. The latter may be exposed sequentially within one stream. If a path first becomes viable on a fresh move, charge the appropriate reference bound at the first activation of that role. An exact replay has the same prefix and same outcome. The common walk, projection and gate list charges count all eligible candidates. Hence each reference term is paid at most \(U\) times. This proves (1) under the online group interface. The calculation rounds the larger of the two one-attempt error bounds up to \(2^{-135}\).

| Total ordinary calls \(U\) | \(U2^{-135}\) | Dominant digest-reference allowance, approximately |
|---:|---:|---:|
| \(2^{20}\) | \(2^{-115}\) | \(2^{-186}\) |
| \(2^{32}\) | \(2^{-103}\) | \(2^{-162}\) |
| \(2^{40}\) | \(2^{-95}\) | \(2^{-146}\) |
| \(2^{64}\) | \(2^{-71}\) | \(2^{-98}\) |

These are upper-bound terms at a given query budget, not estimates of the cost of a successful strategy. The relation term has not been assigned a numerical value. In particular, interpreting 95 as a 95-bit attack estimate would be erroneous. See exact fractions and assumptions.

## 3. The group assumption and an alternative proof

### Exactly what must be hard

Let \(G_0,\ldots,G_{4095},U_0,H\) be the actual Ristretto points. Here \(U_0\) denotes the point named `u()` in the code, distinct from the query budget \(U\). Define the generator-relation game. Given the derived bases and public derivation strings, find coefficients
\[
 (c_0,\ldots,c_{4095},c_u,c_h)\ne0,\qquad
 \sum_i c_i G_i+c_u U_0+c_h H=0.
\]
The reduction can generate the entire honest registration, including its randomness, for its input bases. It can give the prover that information. The assumption must cover this distribution and the auxiliary information actually supplied. It is about finding a relation in a cyclic group. Relations exist. Information-theoretic linear independence of thousands of points in this group is impossible.

For independent uniformly sampled group bases *without* public preimage constraints, there is a simple random embedding into a discrete-log instance \(D=xB\). Set each basis to \(a_iB+b_iD\) for independent uniform \(a_i,b_i\). Given a relation \(c\), the denominator \(c\cdot b\) vanishes with probability \(1/\ell\) since \(b\) remains uniform given the points. Otherwise \(x=-(c\cdot a)/(c\cdot b)\). The actual derivation exposes two 32-byte hash outputs for each point, mapped by `from_uniform_bytes`. A reduction using that embedding would also have to sample the correct conditional distribution of map preimages and program the derivation calls. [RFC 9496, Sections 3 and 4](https://www.rfc-editor.org/rfc/rfc9496.html#section-3) explains the element derivation and its distributional properties. We retain the explicit relation assumption for this derivation. We do not assign a plain-DLP loss to this implementation without supplying that sampler and reduction.

A claim against nonuniform algorithms cannot grant arbitrary advice about a single eternal key. Such advice could already contain a relation. Interpret the game over honest derivations before per-instance advice, or as a concrete resource assumption for an installation with no such trapdoor. The review checks nonidentity and absence of equal or opposite compressed bases on the deployed key. Those finite checks cannot establish the hardness assumption.

### Route A. Causal algebraic interface

Require an expression in the input bases for each relevant group element **by first hash exposure**, including elements inside serialized proof bytes whose group branch is completed by the reduction. A later expression for an already named point cannot replace the first expression. The reduction can expand the enrolled points using its registration tapes. For every accepting group equality a mismatch of the two coefficient vectors immediately gives a nonzero relation. Restrict the adversary to this interface. Arbitrary additional points with unknown dependencies cannot simply be postulated to be independent. This restriction is stronger than asking for algebraic representations at final output. It is related to the online extraction ideas in [Tight State-Restoration Soundness in the Algebraic Group Model](https://eprint.iacr.org/2020/1351.pdf).

Let \(A\) be one mask commitment. Project the first Schnorr equation \(zU_0+wH=T+eA\) away from \(U_0,H\). Any nonzero remaining coordinate of \(A\) survives only at one \(e\). Thus \(A=R_0U_0+\eta H\) for a scalar fixed before the ranks. Let \(C_b^g\) be the public gap commitments and \(u_b,v_i\) the projection weights. Put
\[
 Z=\sum_bu_bC_b^g+A-BU_0,\qquad P_i=G_i-v_iU_0,\qquad
 D=\sum_{bi}u_bv_i g_{bi}.
\]
The linear functional \([U_0]+\sum_i v_i[G_i]\) on formal coefficient vectors annihilates \(H\) and all folded \(P_i\). Its value on \(Z\) is \(R_0+D-B\). A nonzero discrepancy can vanish at one update \(Z+x^{-1}L+xJ\) for at most two nonzero \(x\), by multiplying by \(x\). The final Schnorr equation permits at most one exceptional last challenge. The five simultaneous proofs use shared fold coins. The sum bound is \(5(1+24+1)/(\ell-1)\), already inside the reference bound. This proves just the equality needed for the cross-field bridge.

### Route B. Remove the online representation interface at a large loss

The following is a new application-specific argument for **classical** rewindable provers. It draws on the tree method for [multi-round special soundness](https://link.springer.com/article/10.1007/s00145-025-09569-y). The rank draw between the first and second subarguments and the hash schedule require the additional reasoning below. The theorem in that paper is not invoked as a black box for v3.

**What a tree proves.** Fix a marked accepted path. A second response to a different first Schnorr challenge at the same first message determines an opening of each mask
\[
 R_0=(z-z')/(e-e'),\qquad \eta=(w-w')/(e-e').
\]
For the *original* path retain its rank choices, \(B\)'s and initial group claims. At the end of the fold tree, two final responses with the same announcement and distinct challenges give a representation of the final claim in its one final basis and \(H\).

At an internal fold fix the same claim \(Z\), same cross terms \(L,J\) and three distinct nonzero challenges \(x_1,x_2,x_3\). Suppose the three child representations are available. In each child the basis is \(P_L+x_i^{-1}P_R\), so all three can be expanded in the parent basis and \(H\). With \(\{i,j,k\}=\{1,2,3\}\), set
\[
 a_i=\frac{-x_i(x_j+x_k)}{(x_i-x_j)(x_i-x_k)}.
\]
These are \(x_i\) times the linear-coefficient weights for quadratic Lagrange interpolation. They satisfy \(\sum_i a_i=1\), \(\sum_i a_i/x_i=\sum_i a_ix_i=0\). Therefore
\[
 \sum_i a_i(Z+x_i^{-1}L+x_iJ)=Z.
\]
This gives a parent representation even if the prover never supplied any representation of the cross terms. Induct through twelve folds. The same accepting tree serves all five tests. No uniqueness of the extracted coefficients is needed.

Write the recovered representation as \(\sum_i z_i^* P_i+\eta^*H\). The registration and recovered mask give another expression for the same \(Z\). Subtract. A nonzero difference gives a generator relation. If every coefficient agrees, then \(z_i^*=\sum_bu_bg_{bi}\) and \(B=R_0+D\bmod\ell\), as required.

**Why the recovered mask can be treated as fixed before the ranks.** Simply extracting it after seeing the successful projection would not suffice. At every possible first-Challenge-62 prefix fix an independent random continuation conditioned only on eventual acceptance *through that prefix*. For a prefix with zero such probability define a dummy. The auxiliary continuation is a proof device and uses a private copy of the future oracle. Its responses and challenge depend only on the prefix and independent randomness. By the time the real tag-64 input fixes the real first responses, \(R_0\) can therefore be defined from those responses, the real first challenge and this independent continuation. In the equal-challenge case set a dummy value and charge the exception separately. This defines one value per real prefix before the fresh ranks, even on paths that are never accepted. Never condition those real ranks on success. The five field projection bounds apply without a new multiplier for openings. For implementation of the reduction one only needs the auxiliary continuation on the actual accepting path. Deferred sampling has the same joint law.

**Cost and success probability.** Fix the attacker's random tape and use the lazy oracle of Section 2. A prefix \(p_0\) ends immediately before the first fresh assignment for a marked role, including any state in an eager expansion. Define \(s_{p_0}\) as the conditional probability of a well-ordered accepting output that uses that very occurrence at the specified role. This event can be checked by running the public verifier and tracking the chosen hash path. Acceptance need not imply that every queried branch is completed. Keep the already exposed query inputs, answers, adversary state and any fixed setup. Redraw only the unassigned continuation. An accepting path gives the first child. Sample the other children independently by rejection until each is an accepting continuation through that occurrence. Sample for **acceptance**, without demanding distinct challenges in that rejection loop. Charge duplicate challenges afterwards.

For any one designated role the expected sum, over its possible occurrences in a run, of the indicators that they were reached is at most \(U\). If the chance of reaching a prefix is \(w_{p_0}\), its contribution to the expected number of extra trials for one sibling is
\[
 w_{p_0}s_{p_0}(1/s_{p_0})=w_{p_0}
\]
when \(s_{p_0}>0\), and zero otherwise. For two independent accepted children the conditional probability of a duplicate challenge is bounded by the maximum atom \(1/((\ell-1)s_{p_0})\). Thus after weighting by actual acceptance the total per sibling pair is at most \(U/(\ell-1)\). This argument does not presume uniform challenges after acceptance.

For the recursion, before any duplicate pruning, replacing a suffix by an independent draw conditional on the same event preserves the marginal distribution of a marked accepting execution. To see this, partition accepted executions by their unique first-activation prefix for that role. The replacement keeps the prefix and draws from its original conditional law. Each fixed child path in the recursive tree therefore has the same marginal law as the original accepting path. Shared ancestors cause correlations but do not change the expectation or union bound. Unique earlier roles and ancestor cross terms are forced by the forward path in Section 2. Keep the whole registration and generator table fixed in every copy. This is a proof by resetting an algorithm in an ideal oracle experiment. There is no operation on the deployed verifier or a user's live client.

There are \((3^{12}-1)/2=265,720\) ternary nodes and \(3^{12}=531,441\) final Schnorr nodes. The fold subtree requires \(2\cdot3^{12}=1,062,882\) accepting leaves, including the original. Add one extra continuation for the first Schnorr opening. This gives 1,062,882 extra accepted suffixes in all and 1,328,602 sibling pairs to charge. The expected number of attempted extra executions is at most \(1,062,882U\) **unconditionally**. A conditional claim of this cost per rare success would be unjustified.

For an explicit strict-time reduction, stop after \(B_{\rm work}\) extra executions and charge Markov's inequality. A conservative bound for this route is
\[
 \Pr[\text{false acceptance}]
 \le U\,2^{-135}+D(U)+\frac{1,328,602U}{\ell-1}
 +\frac{1,062,882U}{B_{\rm work}}+
 \operatorname{Adv}_{\rm rel}(\mathcal R_{B_{\rm work}}).
 \tag{2}
\]
The last advantage includes the original execution, the specified number of resets and the interpolation work. For an expected-time relation assumption use the stated expected cost and omit the cutoff term. The retained \(2^{-135}\) upper bound includes a harmless surplus from Route A. Neither route establishes a concrete bit level for the fixed installation. The expense of the second reduction makes its quantitative interpretation particularly weak. The online proof and actual response time do not change.

accounting.py checks the interpolation weights over 364 small-field triples and four triples modulo the Ristretto order, the prefix averaging identity and duplicate inequality on 511 finite success sets, and the tree counts. Those tests support the derivation. A formal proof of this new composition and independent cryptographic review remain desirable.

## 4. Stateful simulation of the full public transcript

### Definition of the experiment

The underlying [constrained-code IOPP work](https://opencryptology.org/2026/391) analyzes honest-verifier zero knowledge for oracle protocols. V3 also sends the original-row paths, cross-field arguments, hash openings, work witnesses and serialized padding. They all enter the distribution below.

Give a classical observer the public enrollment, including the 1,011,400-byte verification key, the fixed profile, and oracle access. For each of \(s\) **sequential successful** responses, give the simulator the public statement including the exact ordered answer bytes. The later requests can be functions of earlier transcripts. The experiment supplies the same next public statement in the two games up to the first difference. A public result may depend on the database and on query history. Require it to be determined independently of the new proof coins. In particular this is a simulation of the evidence accompanying those results. It is not a simulator for result selection, capacity refusals or a service that discloses the time or number of retries.

Assume honest enrollment, nonidentity \(H\), private registration coins, fresh independent proof tapes, classical programmable random-oracle access and the public scheduling law below. The observer may have auxiliary information about rows. It may not have the unpublished enrollment randomness, privileged oracle logs or a different unsimulated history of the same secret setup. Initialize from enrollment or with a consistently installed history of disclosed paths, salts and public oracle values. The latter qualification is essential for a stable key. We do not condition on an arbitrary rare transcript or require an arbitrary fixed SHA-256 root to be explained in a separately initialized, read-only oracle.

The simulator uses one global lazy function for all tags. A read returns its existing value or samples an independent 256-bit output. An assignment to an already fixed input must agree. Stop the coupling at the first programming conflict. When the simulator needs a private tree, assign independent labels to its nodes and set the two-child hashes to those labels. Only the leaves need to be late-bound. This can be done eagerly in polynomial time. Public, unblinded commitments such as the hash of the final reveal are evaluated by the ordinary function. The public identifiers \(C_D,C_F\) stay fixed. The simulation offers no protection against information inferred from them or from the public answers themselves.

### Producing one packet

**Registration and answers.** Keep the original-order depth-20 tree across calls and profiles. Use the actual registered answer root at its apex. Assign the other labels and install the tag-21 hashes once. For the first appearance of an ID sample its salt, record the public vector and set tag 20 on the little-endian ID, salt and vector to that leaf label. Reuse all of them thereafter. Padded leaves use private salts under tag 22 and never occur as answers. Return the exact sibling sequence the verifier consumes. Two paths sharing a subtree use the same label, even in different packets. Earlier exposure of an undisclosed salted input costs a salt guess. Under uniform blinds the 31,605 public points are independent uniform translates conditional on the enrollment data. The simulator simply keeps the public key supplied to it. No decommitment or generator-relation assumption is needed for this privacy step.

**Early commitment.** Use new 101/102 labels with the prescribed salt and index encodings, then compute the ordinary initial challenge, supply a fresh main root and sample the 192 early indices. Sort and deduplicate as in seed.rs. At each distinct position choose eight uniform base elements and a salt. Install the leaf and produce the specified path. In each column the map on the 256 independent high coefficients contains the minor
\[
  \operatorname{diag}(x_i^{12288}) (x_i^j)_{0\le j<t},\qquad t\le192.
\]
Its determinant is nonzero at distinct nonzero sites. These are uniform rows even conditional on the low coefficients. Run the entire probe and seed stream normally. The later linear check must still be consistent with these openings. The remainder of the simulator works for every hidden word consistent with them.

**Five group statements.** First sample the five \(A\)'s as independent uniform points. For a Schnorr stage with claims \(Z_j\), bases \(P_j,H\) and common coin \(e\), draw both wide-hash outputs first, apply the actual little-endian reduction, draw independent uniform \(z_j,w_j\), and set
\[
   T_j=z_j P_j+w_j H-e Z_j.
\]
Compute the ordinary stage digest on the five announcements, including \(A\) at the initial stage, and install the two chosen outputs at the 40/41 inputs of this digest. For the first stage take \(P_j=U_0,Z_j=A_j\). The later one uses the actual folded bases and claims. The fresh \(H\) randomizers make the announcements uniform even if a basis vanishes. For fixed coin, the mapping from honest randomizers to responses is a translation. These are therefore the correct joint laws. A prior hit to the state or announcement input is charged below. Choosing a response and then simply accepting the actual hash coin would not implement this step.

Obtain the ranks after the first responses, with no programming at 63. Put \(A_*=2^{107}\) and \(L_*=2^{248}\). Given any honest signed projection \(|D|<A_*\), the private integer \(R_0\) ranges uniformly over \([2A_*,2A_*+L_*)\). Use five independent uniform public integers on
\[
 I=[3A_*,L_*+A_*).
\]
For each \(B\in I\) there is exactly one private preimage \(R_0=B-D\). Earlier commitments are independent of the mask integers in this hybrid. Mask blinds hide them, the early positions reveal no mask and the encoded witness has only a random root so far. Thus the rank draw also preserves the required preimage law. On a retained draw the distribution of all five integers agrees for every projection. The one-coordinate discard rate is \(2^{-140}\). The actual service tries up to twice with new randomness. Coupling away **any** first discard is conservative and removes the need to program hidden paths for the discarded attempt. The smaller double-refusal probability, below \(2^{-275}\) under ideal independent coins, is an availability bound.

After the \(B\)'s, draw each of the 120 cross terms as a fresh uniform point. In the real proof each is independently translated by a fresh multiple of \(H\). Compute all twelve folds with the ordinary coins, perform the second response-first Schnorr simulation above, then hash the complete serialized group proof to resume Section 1. This construction never opens an integer mask or a folded scalar. Follow the public verification rule for all updated claims.

**Application and internal sumchecks.** For each independent degree-\(d\) round mask \(g_j\), replace the linear coefficient by \(\lambda_j=2g_{j0}+g_{j1}+\cdots+g_{jd}\). This is an invertible coordinate change. The initial masked sum is a translate of \(2^{f-1}\sum_j\lambda_j\) for \(f\) rounds. In the four WHIR batches it is the mask sum itself that is sent, followed by the combination coin. Send one uniform value in each case. The incoming WHIR target remains the exact scalar previously computed.

Condition on the endpoint sums and the terminal-wire pads for the distributional argument. At round \(j=0,\ldots,f-1\), coordinates \(0,2,\ldots,d\) of the message are a translation of \(2^{f-j-1}\) times the unused corresponding coefficients. The translation can depend on the prior path, the private polynomial and future endpoint sums. It does not depend on these fresh coordinates. Thus draw the transmitted coefficients jointly uniformly even on an adaptive path. Reconstruct coefficient one from the preceding total and compute the new evaluation. For the application each of the five terminal wires has its own independent pad in a distinct row with vanishing product. Each pad has nonzero multilinear weight if none of the 42 path coordinates is zero or one. In that case draw all five terminals uniformly. The required application mask evaluations are residuals of these very equations. They must not be drawn again. Form the eleven-term target and the successive WHIR residuals deterministically using these values.

**Three switches.** Each source, packed sumcheck mask and switch mask gets a separate tree. Assign each tree when its cap is due. Draw whole opened rows in the correct field. The first source has 64 or 32 base elements per row. Later sources have extension elements. Each physical mask here has width one. Fold opened rows with the public weights. The old folded randomness becomes part of the new switch-mask payload. In the out-of-domain evaluation at \(\rho\), the single extra pad has coefficient \(\rho^{m+c}\) for old message length \(m\) and coin length \(c\). When \(\rho\ne0\), any chosen evaluation gives a unique pad for every old word. Sample the answer uniformly, then use the prescribed work witness, old sites, batched spot equation and next public target. This eliminates one out-of-domain observation. It would need revision for a second observation with the same pad.

**Terminal reveal.** Write \(x\) for the folded source, seven carried mask messages and their encoding coins. The public functional \(M\) ignores the encoding coins and has known target \(t=M(x)\). The constant coefficient of the final packed sumcheck mask has weight one, so \(M\ne0\). The real prover draws uniform \(z\), commits its fresh encodings, sends \(\mu=M(z)\), then reveals \(y=z+\gamma x\) after receiving \(\gamma\). The simulator can therefore proceed in the following order.

1. Set up four fresh trees, one for the source and three for batches of equal-height masks. Send their labels and uniform \(\mu\), then obtain \(\gamma\) from the ordinary transcript.
2. Sample uniform \(y\) on \(M(y)=\mu+\gamma t\). Solve for the weight-one coordinate, leaving all encoding coins uniform. For fixed \(x\), translation by \(\gamma x\) is a bijection from the corresponding fiber of \(z\). Compute the actual public reveal digest, including all randomness and partial-level padding. Sample the common opening sites.
3. Draw the carried rows at these sites. For the last source use the multilinear fold of the physical opening as \(a_i\). For each carried mask use its own evaluation as \(a_i\). Supply the corresponding **fresh** opening as
   \[
        b_i={\rm Enc}(y)_i-\gamma a_i .
   \]
   Assemble equal-height fresh rows in their actual batch order. Install the leaves and return the required paths. This equation accounts for every one of the 26,160 paired equalities independently checked in the public fixtures.

**Why this is joint.** Condition first on the already computed scalar target. The blind reveal has the affine distribution above for *every* consistent \(x\). The paired openings then disclose only the carried openings in addition to that reveal. Physical mask openings have fresh encoding coins independently of their payload. Remove those encodings from the conditional distribution before eliminating a switch pad. After eliminating the pad, the out-of-domain observation imposes no constraint on the previous encoding coins. Remove the internal masked rounds by the triangular argument and go back one stage. Induct to the application, including the early precommitment and rank masks. In particular one must never condition simultaneously on a previous column's private encoding coins and their unpublished copy in the next payload when claiming that the previous column is still hidden.

**Framing.** Use the public verifier's schedule throughout, including nonce selection as qualified below. Serialize the same constituent fields, counts and canonical encodings. Emit the 13,396 public bytes and pad the proof frame to 532,480 or 466,944 bytes using zeros. Variable multiproof lengths, deduplication and nonce values must have the simulated distribution even though the frame size is fixed. The local service diagnostic object contains private quantities and is outside the packet.

### Unsalted leaf programming and sequential composition

For tag 11 the input is a canonical row **without salt, position or tree ID**. Arbitrary uniform labels would not by themselves hide a guessable leaf. In v3 every physical source and every packed or switch-mask column has \(c=q_s+2\) independent high coefficients for \(q_s\) possible distinct openings. At distinct nonzero sites the same scaled Vandermonde determinant gives rank \(q_s+2\). After the openings, any one or two additional distinct sites are still uniform and independent within the column. This is a two-site statement. It does not assert that the remaining codeword is a table of independent rows.

Consider any comparison relevant to late programming, in the ideal label experiment, with the backward elimination above.

* A hidden physical row compared with a specified known input has hit probability at most \(1/Q\). Even the narrowest extension row has \(Q\) possibilities. The first source has more than this many. A comparison of different sites of the same physical tree uses the two-site statement.
* Conditional on the reveal, a fresh site is an affine image of its carried site. The source fold has weights summing to one. Exclude \(\gamma=0,-1\). The first exception can remove the unknown term and the second can cancel the coefficient in a same-site comparison to the carried value. For a fresh batch the corresponding carried masks have independent encoding coins. At distinct sites apply the two-site statement to the relevant member. Different serialized widths cannot give the same input.
* For dependent physical trees first eliminate the later coins. The later encoding retains a uniform row even conditional on the earlier payload and coins. The public reveal, external guesses and previous *public* openings are known-input comparisons. For comparisons of fresh and carried rows at opened sites, apply the pair bound immediately **before** drawing those rows. After drawing, preserve all deterministic copies. Repeated public inputs to an unprogrammed ordinary hash share their function value.
* Assign labels under tag 12 to the actual child pairs. Accidental collisions between unrelated private sites, guesses of hidden inputs and preassigned inconsistent inputs are charged as first bad events. For salted trees charge guesses of salts. For an internal node first exposed as a label while its children remain hidden, charge guesses of a hidden child. Later legitimate reads of the installed input are free.

This is a deferred-decisions argument. One may complete the *real* hidden words from their conditional laws for the coupling without ever giving those completions to the simulator. Evaluate the probability of a first hit on the simulated trajectory with fresh labels, without conditioning the prior hidden rows on all previous guesses having missed. In that experiment observer queries are functions of public history, its own coins and lazy-oracle replies. A repeated adaptive request reuses the answer table and the global oracle. All other trees and masks start afresh. The same argument applies to the next successful request by induction. There is no fixed reuse quota in this experiment. The loss grows with the whole history.

### Finite joint-law check

joint.py checks a reduced model that retains a previous encoding, its switch pad, one new source, the carried payload containing the old coins, and **both** fresh partners. Over \(\mathbb F_5\), write \(F=(w,a_1,a_2,a_3)\), \(F^+=(F,d)\) for polynomial coefficient vectors. Reveal \(F(i)\) and \(F^+(\rho)\). Put the message \(w\) and the payload \((a_1,a_2,a_3,d)\) in separate encodings, each with three new high coins and one opening. The residual has target \(F^+(\rho)+\lambda F(i)\). Use a real blind vector of length eleven. The modeled packet has 18 field coordinates and three independent affine constraints from the scalar target and paired openings.

For all 3,840 choices of nonzero sites, \(\lambda\), and allowed \(\gamma\), both the real map on 21 independent coins and the simulated map on 15 have rank 15 in the same affine fiber. This proves equality of their finite distributions for all five messages in that model. The test also checks 403,200 conditional differences of hidden rows, including corresponding fresh and carried rows. The results supplement the earlier per-component tests. This is a finite exact check of the algebra. It omits hashes, groups and the other rounds. The replay in Section 1 uses real public proofs. Neither program generates simulated production packets.

### Accounting for statistical distance

Define \(m\) as the total number of physical private WHIR row sites, counting even unopened rows. Per packet this is 811,008 for default and 3,457,024 for compact. Sum the four source heights, all seven carried-mask heights, the last source height again, and one height for each fresh equal-height batch. Count the public reveal through the ordinary hash queries instead. Let \(V\) bound **all** sites and oracle calls of the ideal comparison, including the setup, tree nodes, public digests, preceding simulated traffic, grinding, all outside queries and verification. Use a specified cap and add the chance it is exceeded. In particular an unbounded oracle adversary does not get a small bound.

Under the hypotheses of this section, a conservative hybrid accounting for the distinguishing advantage of the joint view, clipped to one, is
\[
 \begin{split}
 \Delta \ \le\ &
 \frac{m(m+V)}{Q}
 +\frac{64(V+1)^2}{2^{256}}+\frac{89s}{Q}
 +\frac{2s(V+1)}{\ell}\\
 &+\frac{(31{,}605+159s)\ell}{2^{512}}
 +\frac{14s}{\ell}
 +\frac{10s}{2^{140}}\\
 &+\Delta_{\rm coins}+\Delta_{\rm schedule}+\Pr[\text{cap exceeded}].
 \end{split}
 \tag{3}
\]
This is the proposed bound for the mathematical packet experiment. It assumes a faithful implementation including serialization. If the software implements a different distribution, a separate comparison to that distribution is necessary.

* The first term charges private row comparisons and outside guesses. The second covers salted inputs, hash-label conflicts and prior state guesses. At most a constant number of relevant 32-byte slots is involved in a tree input or challenge reference, as in Section 2. Hidden salted inputs require the correct salt or a conflicting output. Count each site against all preceding sites and calls. Hash comparisons of public data using the same input are evaluated consistently.
* The 89 exceptions consist of two excluded values on each of 42 application points, zero on each of three switch points, and two excluded terminal values. Each of these draws occurs after a fresh unground digest in the ideal schedule. The application and switch positions of these draws are important. No analogous uniformity is assumed merely because a challenge follows a successful work search.
* Each of two announcement stages costs at most \((V+1)/\ell\) for guessing a freshly randomized group input, using just one of the five independent blinds. The stage digest itself is covered by the label term. Preselect whole 512-bit expansions and preserve the actual conditional expansion law when passing to a uniform-scalar hybrid.
* Setup uses 31,605 wide scalar reductions. Each retained attempt has five mask blinds, ten first randomizers, 120 cross-term blinds and ten final randomizers, plus fourteen wide challenge expansions. This gives 159. The challenge-zero allowance is \(14s/\ell\). The conservative retry term charges the first-attempt discard in the comparison and allows for normalizing a successful reply. One may couple to the game that stops on the first discard before generating any second attempt. This avoids counting a failed branch as an extra observable packet. If additional rare software failures are included in a conditioned experiment, add the corresponding conditioning cost.
* \(\Delta_{\rm coins}\) covers replacing the actual seeded streams by independent tapes across enrollment and proofs, including state reuse or seed failures. The code obtains fresh seeds from the operating system. [Base-field sampling](../../../third_party/plonky3/goldilocks/src/goldilocks.rs) uses rejection. The ideal tape calculation alone gives no bound on the concrete generator.
* \(\Delta_{\rm schedule}=0\) only in a model where the simulator can reproduce the law of the nonce choices from the public prefix, oracle and independent randomness. A timing exclusion by itself does not imply this. A capped simulator must also count its sampling and work-search tails. Use the same work strategy in both games.

accounting.json includes examples using a hypothetical \(V=2^{40}+2^{24}(1+s)\) and counts all physical row sites. At 1,000 successful sessions the displayed statistical terms sum to approximately \(2^{-122.31}\) and \(2^{-120.27}\), respectively. The example assumes the cap holds. Its subtotal omits the last line of (3). It is neither a measured advantage nor a system security rating. A smaller packet can have a larger number of private hash sites.

### What remains open in the executable

The active application enables the [parallel feature](../../../third_party/plonky3/whir/Cargo.toml). To check its nonce law separately from the database, nonce.py repeatedly called the exact challenger on a fixed synthetic public prefix with eight workers. The challenger was cloned from the identical initial state for each repetition. The hash implementation was unchanged. Both the native predicate and a separate SHA-256 calculation accepted all 192 selections.

| Work bits | First valid integer | Distinct outputs in 64 repetitions | Outputs different from first valid integer |
|---:|---:|---:|---:|
| 1 | 0 | 2 | 1 |
| 11 | 2,491 | 4 | 64 |
| 12 | 24,642 | 3 | 64 |

These are one run's observations. Frequencies can vary. This shows why a simulator that always uses the minimum would not match the current selection rule. The experiment has no private input and cannot measure whether a private input influences that law.

The [64-bit grinding implementation](../../../third_party/plonky3/challenger/src/serializing_challenger.rs) uses Rayon's `find_any`. A valid nonce is in the public proof. Racing workers may choose a different nonce on the same public input. Even without revealing time, the winner is observable. The implementation review has no proof that the conditional law of that winner is independent of the prior private computation. No observed disclosure of database information is claimed. An implementation that selects the minimum qualifying nonce in consecutive public windows with a deterministic minimum reduction would remove this assumption. It can keep the current verifier predicate. It should be measured separately. The reviewed code is unchanged.

The ideal simulator provides a distribution of successful transcripts together with oracle answers. It uses programming for the stable answer root, the ephemeral commitments and the two Schnorr stages. It cannot be run against an independent fixed SHA-256 function to explain a pre-existing arbitrary public key. The earlier [upstream sumcheck simulator](../../../third_party/plonky3/sumcheck/src/zk/simulator.rs) covers specific wire distributions. A full executable simulator with a programmable backend for this application has not been supplied. The algebraic argument and the finite checks do not establish perfect zero knowledge, simulation soundness, concurrent security, malicious enrollment security or a quantum random-oracle result.

## 5. Review decision and reproduction

**Suitable research claim.** For the stated trusted registration and precise public inputs, the v3 design has a conditional argument for exact top-100 answer soundness and a sequential simulation argument for the accompanying evidence in a programmable classical random oracle. Equations (1) and (2) express alternative group assumptions and reduction costs. Equation (3) gives the privacy accounting under its own hypotheses. The public setup is extra information available before a query. The answer IDs, answers, ties that can be inferred from them, stable answer openings, chosen profile, program identity and deterministic roots are observable. The simulator specifically explains the extra opening bytes relative to the public history. There is no need to send the private interval list, enrollment randomness or diagnostic output.

**What to require before strengthening the claim.**

1. Specify and test a public deterministic nonce policy. Pin the exact random tape, parameter and encoding interfaces used in the theorem. Keep logs and service timing outside the packet API.
2. Have an independent cryptographer check the simultaneous nested-branch exposure argument, the conditional prefix resampling in Route B, and the chosen generator-relation game. Route A is the conservative research model until that review. In particular a final-output algebraic assumption by itself is insufficient for Route A.
3. Check the conditional same-set coding theorem and list bounds against the locked profiles. Mechanize the link from the executable acceptance predicate to the existing integer theorem. The latter begins after the proof-system statements have been established.
4. Exercise a complete stateful simulator in a dedicated programmable-oracle test environment, including histories that share old answers and interleave profiles. Require byte-level agreement with the public verification interface in that environment. This would test implementation coverage in addition to the mathematical distribution argument.
5. Before any preprocessed polynomial lookup, freeze the stronger specification for the current system. A replacement will need its own private indexing, binding, randomness reuse and extraction analysis. None of the bounds above automatically transfers to a lookup.

**Reproduction.** From the project root, use Python 3.10 or later and the pinned Lean 4.24.0. For replay, also use the local Rust nightly toolchain, locked offline Cargo dependencies and the retained v3 public fixtures. The scripts do not read the private registration. They create temporary builds and check outputs in `.local`.

```sh
sh moment_whir/security/review/check.sh
sh moment_whir/security/review/check.sh --replay
python3 -B moment_whir/security/review/nonce.py > .local/review-fresh-nonce.json
shasum -a 256 -c moment_whir/security/review/review.sha256
shasum -a 256 -c results/security-v3/after.sha256
```

The first command checks the Lean theorem, earlier masking and bound calculations, exact fractions, group identities, stored public nonces and reduced joint-law model. The second includes the first and replays the 80 public packets. The third repeats the public nonce experiment. The last two validate the separate review files and the original v3 integrity manifest. All 3,382 original entries matched during this review. The latter manifest is limited to the files it lists. No new performance benchmark, enrollment or production proof was generated.

