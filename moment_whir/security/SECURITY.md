# Moment-WHIR v3 security argument

**Scope.** This analysis covers the two fixed builds in build.sh, the existing SIFT1M registration, and successful single-packet responses. The goal is exact top-100 with arbitrary choices at the cutoff. The proof is an argument of answer correctness under trusted registration. There is no claim of knowledge extraction for an entire private database.

| Result | Status and premises |
|---|---|
| Interval test and top-k implication | Proved for arbitrary finite lists of integers in [Lean](Moment.lean), including equal distances and multiplicities. Hypotheses include coverage, valid interval checks and correct exception budget. |
| No modular ambiguity | Lean lemmas for lifting, packing, common mask support and carries, plus integer bounds. They require the registered gap bound and the stated field checks. The Lean theorem `residue_top_k` starts from field congruences and the registered bounds. |
| Soundness | Reduction below for the classical interactive protocol with binding oracles, causal group representations and the stated RS theorem. Exact rational calculation gives error below \(2^{-135}\) for one execution in this model. |
| Privacy | Sequential, public-statement simulation argument below in an ideal hiding-oracle hybrid, with a conditional compilation argument in the programmable random-oracle model. It requires fresh coins, honest enrollment, private enrollment randomness and the stated transcript assumptions. |
| Concrete executable | Tested with the pinned key and dependency snapshot. The random-oracle compiler, group model, serialization and correspondence of Rust to the mathematical protocol are assumptions. There is no unconditional theorem for the binary or claim of perfect zero knowledge. |

## 1. Statement, setup and experiments

Take \(N=10^6,\ W=2^{20},\ K=32768,\ d=128\). The statement \(s=(C_D,C_F,q,100,S)\) has the canonical 13,396-byte representation. An independent channel pins the program, profile, \(C_D,C_F\), and the database-specific public [verification key](../parameters/vk). Its SHA-256 is `2723f8b6ef265de3eaf5dc56b6bedff6fce04f63ac0af96c2662d536f48a3307`. It contains a salted answer root and 31,605 points. This is public setup in addition to the per-query packet. Two commitment strings alone cannot replace enrollment.

A trusted registrar checks the original rows, the two-means permutation, the original-order salted answer tree and the blinded column commitments in that permutation. It certifies the numerical bound in Section 5 and the association of the pinned roots with this enrollment. [Reconstruction](../preprocessing/prepare.py) checks the source, reproduces the original forest digest from its frozen manifest, regenerates the order and calls registration and commitment checks. The online verifier never proves the correctness of the historical forest or its construction. \(C_F\) is a pinned context identifier here. No online step uses the correctness of the search heuristic. The original deterministic roots can disclose information to someone testing candidate databases.

**Soundness experiment.** Fix this enrollment before the request. A malicious prover may know all rows, salts and blinds. It chooses a public statement. Success requires an accepted packet with a wrong root or predicate, a substituted answer or an omitted row strictly closer than some answer. The client checks the intended query and context. The conclusions also hold conditioned on a prior history under the fresh-challenge assumptions below. A standalone packet verifier checks the embedded statement. Use `verify-expected` when an expected tuple is available.

**Privacy experiment.** Give a classical observer public setup and the successive public statements. It can choose later requests from earlier views. Compare real packets and oracle answers with a single stateful simulator given just those public inputs. The simulator has no row order, unseen rows, registration secrets, moments or prover random tape. Evaluate the joint view from honest enrollment, or initialize the simulator with consistent prior public openings. Assume no auxiliary access to the registrar's unpublished hashes, salts or randomness. A successful proof is the unit of observation. No protection is claimed for timing, refusal, the selection of queries, local logs, cache state, prover compromise, malicious prover exfiltration or information inferred from answers. An arbitrary history of a different protocol is outside this experiment.

**Acceptance and completeness.** [Validation](../src/database.rs) requires exactly 100 increasing in-range original IDs. It recomputes leaf hashes with tag 20, ID, 32-byte salt and signed bytes, merges adjacent siblings for 20 levels under tag 21, uses exactly the supplied other siblings and checks the pinned root. Padding uses tag 22. Under binding, the answers are therefore distinct registered rows, even when values repeat. Bias each coordinate by 128, preserving squared distances. Set
\[
 T=\max_{x\in S}\|x-q\|^2,\qquad h=\#\{x\in S:\|x-q\|^2<T\},\qquad
 g_i=\|x_i-q\|^2-T
\]
in permutation order for the gaps. It suffices to prove \(\#\{i:g_i<0\}\le h\).

The honest prover isolates negative gaps, partitions other runs into certifiable groups and pads unused slots. A singleton always passes the arithmetic bounds. The protocol supports a cover of at most \(K\) groups with ten-bit lengths and 48-bit nonnegative slack. This limits completeness. The service can refuse an over-capacity partition, even if a different partition would fit. It consumes that reply before processing another request. It never truncates to make a proof. Other negligible exceptional events include zero challenges where the protocol requires a nonzero value, failed randomness generation and bounded mask retries. No assertion of universal service availability follows.

## 2. Ordering and idealizations

Use \(p=2^{64}-2^{32}+1,\ E=\mathbb F_{p^3},\ Q=p^3\) and the Ristretto scalar order \(\ell=2^{252}+27742317777372353535851937790883648493\). All references to field errors use \(Q\) unless explicitly specified.

1. The transcript fixes v3, profile, answer root, digest of the verification key, the complete public tuple, WHIR parameters and the fresh early root. Sample \(r\in E\).
2. Commit the \(2^{23}\)-cell base-field witness including the walk and masks. Only now sample the early positions, bind the responses and sample their batching weights.
3. Execute the group protocol for the gaps. Absorb the entire proof before its five field equations are combined. Then sample the gate challenges, run the two masked sumchecks and absorb their terminal wires.
4. Sample eleven extension coefficients for one linear relation. Run the hiding WHIR protocol for that relation, including internal mask commitments and the final reveal.

For the interactive reduction, fixed roots define immutable finite vectors before the subsequent challenge. Erasures or malformed sites cannot be opened. Independent public coins are uniform at each indicated move. A prover may adapt after each move. Computational binding, concrete sampling, group assumptions, random-oracle compilation and repeated attempts are treated separately in Section 7. Section 6 shows why the first WHIR commitment fixes a **list** of at most \(L_0=10\) relevant messages in both profiles. No extractor giving a unique low-degree polynomial is assumed. We show that, except at the charged moves, every candidate surviving all checks implies the desired statement. This order also avoids treating a post-challenge choice of candidate as a pre-challenge commitment.

## 3. Binding the gap vector to the registered rows

The [Artemis approach](https://arxiv.org/pdf/2409.12055#page=7) motivates the external commitment check. Our integer projection and group fold need a separate argument because the scalar fields differ.

For block \(b\), take the actual columns \(d_{bij}\) of biased coordinates and their squared norm in column 128. The 245 blocks have width 4,096 except the final block of 576. The commitments are
\[
 C_{bj}=\sum_{i\ {\rm real}}d_{bij}G_i+\beta_{bj}H .
\]
The verifier forms
\[
 C^g_b=C_{b,128}-2\sum_{j<128}q_j C_{bj}
              +(\|q\|^2-T)\sum_{i\ {\rm real}}G_i .
\]
Its \(G_i\) coefficients are the true signed gaps. Using all 4,096 generators for the last constant would change this statement.

### Causal group representation hypothesis

Work in a classical algebraic representation model. The proof analysis can attach formal linear expressions to every group element at first use, including a challenge query that hashes it. Expand public inputs using their genuine coefficients in \(G_0,\ldots,G_{4095},U,H\), with formal additional generators if needed. Prior honest outputs can be expanded with their generation tapes. Expressions are irrevocable before the next coin. Valid group equalities imply coefficient equalities except for a charged nontrivial generator relation. This is an explicit hypothesis about the adversary and hash-query interface. Plain discrete-log hardness by itself does not provide the causal representations. The actual verifier does not compute them.

### One projection

Five copies run in parallel. For a copy the prover commits \(A=R U+\eta H\) and sends a first Schnorr announcement. For each accepted equation \(zU+wH=T_0+eA\), project away \(U,H\). A nonzero remaining coefficient in \(A\) can pass for at most one challenge \(e\). Except for that event \(R\) is a fixed scalar before the projection. The first responses are bound before drawing independent uniform 32-bit vectors \(u_b,v_i\). The claimed masked integer \(B\) is checked in the common interval of Section 8 and fixed before the folds. Write
\[
 D=\sum_{bi}u_bv_i g_{bi},\qquad
 P_i=G_i-v_iU,\qquad Z=\sum_b u_b C^g_b+A-BU.
\]
Define the functional on formal group expressions
\[
 \lambda(P)=[U]P+\sum_i v_i[G_i]P.
\]
It vanishes on \(H\) and every \(P_i\), hence on all folded bases. Initially \(\lambda(Z)=R+D-B\).

At each of 12 rounds the two cross terms \(L,J\) precede a nonzero \(x\). The update is \(Z'=Z+x^{-1}L+xJ\). If the old functional is nonzero, \(x\lambda(Z')=\lambda(L)+x\lambda(Z)+x^2\lambda(J)\) is a nonzero polynomial, so the discrepancy disappears on at most two choices. The last announcement precedes the Schnorr challenge. Applying the functional to the final equation shows a nonzero last discrepancy survives on at most one choice. The union bound for all five copies is \(5(1+24+1)/(\ell-1)\), even though the copies share the fold and Schnorr challenges. This argument establishes the needed projected equality. It does not extract every folded opening.

For completeness write \(z_i=\sum_bu_bg_{bi}\). Given \(B=R+D\), \(Z=\sum_i z_iP_i+\eta' H\). The honest cross terms pair \(z_L,P_R\) and \(z_R,P_L\), with independent blinds. Expanding the inner product of \(z_L+x z_R\) with \(P_L+x^{-1}P_R\) gives exactly the update, including the corresponding linear combination of blinds.

### Crossing fields

Fix a candidate message \(w\) and its five mask cells \(m_a\) before the projections. The elementary bound \(|g_{bi}|\le128\cdot255^2\) gives
\[
 |D|\le 10^6(2^{32}-1)^2(128\cdot255^2)<2^{107}.
\]
Column accumulations fit signed 64 bits, products and the final sum fit signed 128 bits. Write the adversarial scalar \(R\) canonically in \([0,\ell)\). The group equality implies \(B=R+D-k\ell\), where \(k\in\{-1,0,1\}\) by `three_carries` in [Moment.lean](Moment.lean). The field equation requires
\[
 \sum_{bi}u_bv_i(w_{bi}-g_{bi})+m_a-R+k\ell=0\pmod p.
\]
For every fixed carry and any wrong gap, the wrong cell supplies its own nonzero monomial. Its coefficient cannot cancel with the fixed constant. The challenge set embeds injectively into \(\mathbb F_p\). The total degree is two. A union over carries and independence of the five rank tests give \(L_0(6/2^{32})^5\) for all candidates. This covers malicious masks with *no* presumed relationship between \(R\) and \(m_a\). The power batch after the full group transcript costs a further \(4L_0/Q\). It is essential that the ranks are independent across tests and that the WHIR cap and the mask commitments precede those ranks.

## 4. The pre-walk commitment

The early encoding uses eight columns on 65,536 distinct nonzero base-field points. For each column \(c\) and \(0\le i<4096\), write \(j=4096c+i\). Three coefficient segments are
\[
 \sum_{a=0}^{31}2^a b_{aK+j},\quad 2^{34}m_j+U_j,\quad V_j .
\]
Here \(b\) is the boundary bitmap, \(m_j\) now denotes a group length, and \(U_j,V_j\) are first and second gap moments. Append 256 random coefficients per column. Each leaf binds the index, a fresh salt and eight canonical elements.

Any distinct pair of encodings differs at more than \(4/5\) of the sites by the degree bound 12,543. At most one interleaved codeword is closer than \(2/5\) to an arbitrary fixed vector. This fixes a possible schedule **before** \(r\), even for a malformed root. The bitmap packing becomes injective on Boolean bits. The second packing is injective modulo \(p\) for \(0\le m\le1023,\ -2^{23}\le U<2^{32}\), by `pack_injective`. \(V\) is fixed as a field element. Exception and slack bits need not be fixed here.

After the main cap, any of the at most ten messages implying a different word agrees in at most \(3/5\) of positions. Sampling 192 times with replacement costs \(L_0(3/5)^{192}\). Sorting and removing repeats leaves the event unchanged. Two power challenges applied after binding the response check the column and site discrepancies, costing at most \(L_0(7+191)/Q\). The linear map back to the witness includes the random coefficients. In particular a prover cannot freely choose a polynomial whose value happens to agree at \(r\).

## 5. From the gate equations to exact top-100

Write \(M=W+91K\). Let \(a_i\) enumerate the bitmap and the per-slot bits. The ten length bits, 32 bits of \(U_j+2^{23}e_j\), 48 bits of slack \(d_j\) and one exception flag \(e_j\) are disjoint. The verifier tests the polynomial
\[
 \sum_{i<M}t^ia_i(a_i-1)+
 \sum_{j<K} t^{M+j}(U_j^2-(m_j-1)V_j-d_j)
 +\xi\left(\sum_j e_jm_j-h\right)=0 .
\]
These coordinates and the mask coefficients are already in each candidate. Distinct powers isolate each equation. A wrong set of equations costs at most \(L_0(M+K-1)/Q\). In particular, \(e_j\) cannot be fractional. The charge itself is at most \(1023K<p\).

For the second check let \(Y_i\) be the walk committed after \(r\). With independent \(a,\lambda,\mu,\nu\), the residual, up to overall sign, is
\[
 \lambda(Y_0-1)+\sum_{i=0}^{N-2} a^{i+1}
 (Y_{i+1}-Y_i(1+(r-1)b_i))+
 \sum_{j<K}r^j(\mu m_j+\nu U_j+V_j)
 -\sum_{i<N}Y_i(\mu+\nu g_i+g_i^2).
\]
The recurrence starts at exponent **one**, leaving the unweighted second-moment residual separate. A nonzero residual polynomial costs \(L_0(N-1)/Q\). Rejection at \(a=0\) cannot increase unconditional acceptance. Coefficientwise agreement implies \(Y_i=r^{j(i)}\) where \(j(i)=\sum_{t<i} b_t\). Real rows enter the sums exactly once. The last boundary and tail bits cannot remove a row.

It remains to justify equality of counts, first moments and second moments as polynomials in \(r\). On the surviving branch the pre-walk word fixes their claimed coefficients and the bitmap. The true gaps already follow from enrollment and the public cutoff. Hence, if there is any disagreement, take the first nonzero polynomial in this fixed triple. Its degree is at most \(N-1\). Even though a final candidate is selected later, the chance this fixed polynomial vanishes is at most \((N-1)/Q\) once, without a list multiplier. This reasoning uses the earlier union bounds, without conditioning the distribution of \(r\) on success. Counts never reach \(p\). A group past slot \(K-1\) has zero claimed count and cannot contain any row. Padding cannot absorb an omitted suffix.

**Masked sumchecks and linear binding.** The two polynomials above are sums of \(A B\) over a 22-dimensional Boolean cube and \(A(B^2+C)\) over a 20-dimensional cube, with linear terms moved to the target. For each round add a separately committed degree-two or degree-three univariate mask. Its initial Boolean sum is part of the target and its evaluation is part of the terminal equation. A false starting sum either contradicts a checked linear target or must become true in some round. The sent coefficients and the previous sum determine the missing linear coefficient. The discrepancy at the first change is a nonzero polynomial of degree at most two or three fixed before that round's point. Summing costs \(L_0(44+60)/Q\).

There are four final linear equations for the quadratic check (two wires, initial target and terminal mask), five for the cubic check, one for the projection and one for the early code. Nonlinear products at the terminal use the already sent values. The equations are combined with eleven fresh independent coefficients *after* both terminal messages. Any remaining mismatch costs \(L_0/Q\). The dense and deferred evaluators represent the same transpose. A value at index \(i\) contributes the multilinear equality weight \(\prod_j (i_j z_j+(1-i_j)(1-z_j))\). Summing a complete binary block replaces a suffix by the product of its sums, or by geometric factors for powers. A truncated range is the disjoint union of those blocks. The deferred implementation uses this identity, including the signs and constant offsets in the target. Correspondence with compiled code is tested, not formally verified.

**Integer lifting.** On biased bytes define
\[
 L=\min_x(\|x\|^2-510\sum_j x_j),\quad H=\max_x\|x\|^2 .
\]
For any byte query, \(\|x-q\|^2-\|q\|^2\) lies in \([L,H]\). Since \(T\) comes from an authenticated row, \(|g_i|\le H-L\le G=2575624\) for this registration. For a nonempty group
\[
 |U|\le1023G<2^{32},\quad V\le1023G^2<2^{53},\quad
 (2^{32}-1)^2<p,\quad 1022\cdot1023G^2+2^{48}<p .
\]
Thus \(V\) is the true second moment as a residue, and the comparison cannot wrap. Ordinary \(U\) is unsigned, hence cannot equal a negative true sum in this range. Empty slots have zero moments by the walk. No signed lift for an exceptional slot is needed for the counting argument.

**Integer conclusion.** For an ordinary group with sum \(U\ge0\), deleting a negative gap \(x\) increases \(U\) strictly. Cauchy–Schwarz on the remainder would imply
\[
 U^2 < (U-x)^2\le(m-1)(V-x^2)\le(m-1)V ,
\]
contradicting nonnegative slack. Charge every row of every exceptional group. Total charge is \(h\). The \(h\) authenticated answers strictly below \(T\) already consume this allowance. No omitted row can be strictly closer. Equality at \(T\) is allowed. [Lean](Moment.lean) proves this implication by permutation of lists, without deduplicating identical vectors or assuming single-row exceptions.

## 6. Why the WHIR check suffices in the ideal protocol

The following specializes the [local verifier](../../third_party/plonky3/whir/src/pcs/zk/verifier/mod.rs), [switch](../../third_party/plonky3/whir/src/pcs/zk/code_switch.rs) and [terminal checks](../../third_party/plonky3/whir/src/pcs/zk/base_case/verifier.rs). The general approach follows [Zero-Knowledge IOPPs for Constrained Interleaved Codes](https://opencryptology.org/2026/391). The calculations here include local packing, list choices, reserved rows, and shared spots. They do not use a library security-level flag as a theorem.

**Lists.** For a height \(n\), take degree \(k=\text{message rows}+\text{random rows}-1\), \(\rho=k/n\), and the integer threshold \(t\) in bounds.py. Put \(a=t/n\ge1.05\sqrt{\rho}\). A candidate is a complete matrix of column polynomials agreeing with the fixed rows simultaneously at at least \(t\) sites. Distinct candidates share at most \(k\) sites. Selecting exactly \(t\) agreements per candidate, the site multiplicities have total \(Lt\) and sum of squares at most \(Lt+L(L-1)k\). Cauchy gives
\[
 L\le\left\lfloor (a-\rho)/(a^2-\rho)\right\rfloor .
\]
This bound also applies to pairs agreeing on the same sites. In the first code, interpolation at more than \(k\) base-field sites forces even extension-field candidates to have base-field coefficients. The candidate includes all randomness. Converting a list into its message projection only decreases its size.

**External lemma.** Use the same-set list correlated agreement statement of [Improved Proximity Gaps for Reed–Solomon Codes, Theorem 4.6](https://www.math.toronto.edu/swastik/rs-proximity-gaps-2025.pdf#page=28), for a line \(D_0+xD_1\). Except for the exceptional scalars bounded there, agreement with a degree-\(k\) polynomial on *any* \(t\) or more sites implies simultaneous agreement of both components with degree-\(k\) polynomials on those very sites. The lift of the combination is then unique by interpolation on that set. We explicitly rely on that quantitative statement. With
\[
 b=\max(3,\lceil\sqrt{\rho}/(a-\sqrt{\rho})\rceil)+1/2,
\quad
 \delta=\left(\frac{n(2b^5+3b(1-a)\rho)}{3\rho^{3/2}}
                 +\frac{b}{\sqrt{\rho}}\right)/Q ,
\]
the script upper-bounds \(\delta\) by replacing \(1-a\) by one and lower-bounding the square root in the denominator. For each lane of \((1-x)D_0+xD_1\), apply the lemma to \(D_0,D_1-D_0\) and undo the change of coordinates. A collapse from \(2^f\) columns costs \((2^f-1)\delta\), summed over every lane of every fold. A same-set lift is essential for interleaving.

**Invariant.** The live claim must hold for at least one tuple comprising a listed source and one candidate in each carried mask list. At the start there is a single committed source. Track the probability that a false state becomes true at a fresh challenge, or that the verifier accepts a false terminal state. A later favorable choice of list member is already covered. Let \(P\) denote the product of the current mask list bounds.

**Masked collapse.** After a new packed sumcheck mask commitment and its claimed Boolean sum, include that mask's list in \(P\). For each tuple the relation combines the old claim times a fresh \(\varepsilon\) with that sum. A wrong old claim survives the combination for at most one value. In each of \(f\) rounds the prover fixes a polynomial by sending coefficients 0, 2 and 3. The endpoint sum fixes coefficient 1. A false residual survives for at most three field values. After collapse, the source covector folds and scales by \(\varepsilon\), old mask covectors scale by \(\varepsilon 2^{-f}\), and the new mask covector evaluates the univariates at the challenges. These are the partial sums of the product relation with the old constant distributed evenly over the cube. The list-lift lemma ensures each possible child on the folded source comes from an old tuple. The extra error is \((1+3f)P L_{\rm source}/Q\), in addition to the lane bound above.

**Switch.** The new source and a mask containing the previous folded randomness and one extra coefficient are committed before a fresh out-of-domain point. Let \(J=L_{\rm new}L_{\rm switch}\). Each pair specifies a coefficient string consisting of the new message in its polynomial order followed by the switch message. Distinct strings differ in degree at most \(m+c\), with \(m\) the old folded message length and \(c\) its randomness length. A collision at the point costs \(\binom J2(m+c)/Q\). The out-of-domain answer fixed before sampling the old sites can now match at most one distinct string. Different encoding coins for the same string make no difference to this step.

Drop the extra coefficient at in-domain sites. If the resulting polynomial agrees with the old virtual folded source at fewer than \(t\) sites, all \(q_s\) distinct [uniform positions](../../third_party/plonky3/whir/src/pcs/utils.rs) agree with probability at most \(((t-1)/n)^{q_s}\). No list multiplier is needed here because the out-of-domain answer already picked at most one string. Otherwise the string without the pad gives an old candidate. For every tuple either the inherited residual, the out-of-domain equation, or a spot equation is wrong. Batching with coefficient one for the old relation and positive consecutive powers for the other equations costs \(PJ(q_s+1)/Q\). Carry the switch mask into the next stage. This argument allows empty lists and does not require the prover to send a complete polynomial.

**Base case.** The prover commits fresh source and mask words and a scalar \(\mu\) before \(\gamma\). The reveal \(y\) includes encoding randomness. For the final linear covector \(M\) and target \(t_*\), check \(M(y)=\mu+\gamma t_*\) and spot check the encoding against fresh plus \(\gamma\) times carried rows. The reveal digest precedes positions. A group with too few agreeing positions costs the same spot bound, summed across the source and seven mask groups. Shared positions across equal heights require only a union bound. Otherwise apply the line lemma at \(\gamma\) once per group to the pair of fresh and carried vectors. Each listed pair shares at least \(t\) sites, so its count is bounded by \(L\), not \(L^2\). For any such tuple, interpolation gives \(y=z+\gamma x\). If \(M(x)\ne t_*\), the target check passes at only one \(\gamma\). This costs \(P L_{\rm final}/Q\) plus the eight line bounds. The list product at this step is 122,117,732,352 for default and 23,672,021,188,608 for compact. Treating the terminal state as a unique witness would omit this factor.

Combining the first-failure events by a union bound proves the ideal implication used in Sections 3–5. This is a soundness argument for a particular linear relation on at least one admissible message. It does not turn the whole commitment into a uniquely extractable vector commitment.

## 7. Security of the compiled transcript and its limits

The sum of the error bounds above is approximately \(2^{-135.5889}\) for default and \(2^{-135.0822}\) for compact. bounds.py compares rational numbers to powers of two. It includes the application costs, every switch, packed masks and terminal checks, and takes no grinding credit. It does not count generator relations, hash failures, sampling bias, software errors or the adversary's number of attempts.

For a conditional noninteractive result use a **classical**, causally ordered random-oracle compilation. The relevant distinction between a public-coin execution and the many available Fiat–Shamir attempts is also discussed in [Fiat–Shamir Security of FRI and Related SNARKs](https://eprint.iacr.org/2023/1071.pdf). We do not import a bound for a different compiler.

* Assume authenticated roots can be treated as vectors at the query that commits them. In a classical lazy Merkle oracle, follow the preimages already queried at that time. Mark a missing subtree unavailable. Opening it later requires hitting a predetermined digest or producing conflicting preimages. Charge those events, including ambiguous encodings, under commitment failure.
* Assume every accepted challenge path can be exposed as a succession of fresh random moves at the relevant bound prefixes, or an exact replay of a previously exposed move. Include internal oracle queries, attempted forks and verifier-completed paths. Require the group representations at first hash use. Account separately for guesses of future chaining values, prefix aliases, collisions, nonuniform coins and any failure of this exposure. If the adversary sees only part of a multi-coin draw, charge the entire move on the first access and sample its remaining independent entries lazily.
* At a fresh move condition on its prefix, including all earlier branches. The candidate sets and failure witnesses used at that move are fixed. Its first bad transition has probability at most the corresponding term. Reusing an identical move cannot create a new transition. If at most \(B\) fresh attempts occur at **each** move type, the union bound is
\[
 \Pr[\text{false acceptance}]
 \ \le\ \epsilon_{\rm bind}+\epsilon_{\rm repr}+\epsilon_{\rm compiler}
                +\epsilon_{\rm sampling}+ B\,\epsilon_{\rm ideal}.
\]
A cap on successful user requests is not a cap on \(B\). For example \(2^{20}\) offline attempts can lose 20 bits in this accounting, before the other terms. This inequality is conditional on the exposure property. A quantitative reduction establishing it for the concrete buffered hash challenger and nested group transcript remains open.

The [actual challenger](../../third_party/plonky3/challenger/src/hash_challenger.rs) chains SHA-256 tag 10, discarding unused bytes when a message arrives. The [field adapter](../../third_party/plonky3/challenger/src/serializing_challenger.rs) uses rejection for Goldilocks coefficients and uniform bits for positions. Two extension samples seed the group branch (61). The first announcement uses 62, the first responses 64, rank expansion 63, masked values 65, folds 66 and final announcements 67. Tags 40 and 41 expand scalar coins from 32-byte states. Generator seeds use eight bytes instead. Tag 70 hashes the entire branch back into the main transcript. SHA-256 uses separate leaf and internal domains for the independent trees. The profile has fixed arities. One-root caps, canonical reserialization, exact frame lengths, and zero padding are checked. The [Goldilocks serializer](../../third_party/plonky3/goldilocks/src/goldilocks.rs) emits canonical integers. The 512-bit scalar reduction has statistical distance at most \(\ell/2^{512}\) per independent draw from uniform. No post-quantum guarantee or generic 128-bit claim follows.

## 8. Privacy of the complete ideal transcript

Here is a simulator for the successful transcript, followed by the assumptions needed to represent its oracles with Merkle trees and hashes. First replace the private linear codes by ideal row oracles with independent commitment labels. The simulator chooses labels when the protocol commits and lazily assigns consistent opened rows. Random tapes are uniform in this game. Coupling to the honest execution concerns the **joint** view, including all revealed correlations. It is insufficient that individual messages look random.

### Answer openings and early rows

Keep one original-order tree for the whole enrollment. In the programmable oracle, assign the known answer root, sample random child labels for expanded nodes, and program tag 21 on each pair to its parent. On the first disclosure of an answer ID draw a uniform salt and program tag 20 on its ID, salt and public vector to the assigned leaf. Retain that salt, path and label for later queries. Preexisting public openings must be installed consistently. This has the same conditional distribution as starting with a fresh salted tree, up to a prior guess at an undisclosed input, a label collision or a programming conflict. Interior paths depend on public IDs alone. Independently blinded Pedersen commitments are fixed public inputs. Their openings are never simulated or published.

Use a new salted tree (tags 101 and 102) for every early word. After the positions are known, assign independent uniform eight-element rows and fresh salts to distinct sites. For any \(t\le192\) distinct nonzero points, the map from the 256 high random coefficients in each column contains an invertible Vandermonde minor with row factors \(x^{12288}\). Thus even conditioned on all low coefficients the rows are uniform. They can be simulated before any later check, including the linear constraint in WHIR. Deduplication and the number of siblings are functions of public coins.

### The five group transcripts

For fixed \(D\), put \(A_0=2^{107}, L_0'=2^{248}\). The honest integer \(R\) is uniform on \([2A_0,2A_0+L_0')\). Keep a proof only if each \(B=R+D\) belongs to
\[
 I=[3A_0,L_0'+A_0).
\]
For every \(|D|<A_0\), each \(B\in I\) has exactly one preimage \(R=B-D\) in the draw interval by [`one_mask`](Moment.lean). Every accepted \(B\) is therefore uniform on the same interval. Per draw the discarded fraction is \(2^{-140}\), independent of the projection. No honest wrap occurs. On rejection the service starts over with fresh coins and commitments. The ideal probability both whole attempts fail is at most \((5\cdot2^{-140})^2<2^{-275}\). This is a bound on mask refusal only.

To justify conditioning on the preceding transcript, observe that a uniform blind times nonidentity \(H\) makes each \(A\) uniform independently of \(R\). Given \(A\) and the common Schnorr coin \(e\), choose a uniform response pair \(z,w\) and set the announcement to \(zU+wH-eA\). This has the joint law of a real announcement and response by translation of the two honest randomizers. In the random oracle choose the coin expansion in advance and program it as described below. Thus even after the responses, ranks can be generated as in the verifier without conditioning the integer masks. The private residues of \(R\) enter a hidden code. The rest of the simulation works for every consistent value of those residues.

Draw the five \(B\)'s on \(I\). Each fold's two cross terms are independently masked by fresh multiples of \(H\). Sample uniform group elements in their place and update the public folded claims. The final representation Schnorr step is simulated by the same response-first formula with the public folded basis and claim. This works even when an unblinded term vanishes. No folded scalar is revealed. All this uses uniform group scalars in the ideal hybrid. Wide scalar sampling and nonzero checks contribute the small terms described above.

### Application and internal sumchecks

Consider \(f\) rounds and independent degree-\(d\) masks \(g_j\), for \(d=2\) or \(3\). For each mask write
\[
 \lambda_j=g_j(0)+g_j(1)=2g_{j0}+g_{j1}+\cdots+g_{jd}.
\]
Replacing coefficient 1 by \(\lambda_j\) is an invertible linear transformation. The initial masked claim is a witness-dependent translation of \(2^{f-1}\sum_j\lambda_j\), hence uniform. For internal WHIR the mask sum itself is sent before \(\varepsilon\). The simulator sends a uniform field value in either case.

Condition even on the individual \(\lambda_j\)'s and on all terminal-wire pads. At round \(j\), numbered from zero, the transmitted coefficients \(0,2,\ldots,d\) are translations of \(2^{f-j-1}\) times the corresponding as-yet independent coefficients. Translations use previous evaluations, future endpoint sums and the actual unmasked polynomial. The diagonal multiplier is invertible. Induction works on an adaptive path, since the next point is chosen after these coefficients. Sample them uniformly and recover coefficient 1 from the previous sum. This includes the four [internal sumcheck batches](../../third_party/plonky3/sumcheck/src/zk/verifier.rs).

For the application, each of the two quadratic and three cubic terminal wires has an independent pad in a distinct zero-product Boolean row. Its evaluation coefficient is a product of path coordinates or their complements. If every application point avoids zero and one, all five coefficients are nonzero. Prior polynomial messages are uniform even given those pads, so the terminal values can now be drawn independently uniformly. The bad-path probability is at most \(84/Q\) in the ideal game. There is no further independent revelation of a terminal mask. Its required value is the already public residual. The verifier builds the eleven-equation linear target using these simulated messages.

### Code switches and the final reveal

A physical column is the evaluation of the message polynomial with \(c\) additional independent high coefficients. For any \(q_s\) distinct nonzero positions, the map on the high coefficients has full row rank by the same scaled Vandermonde argument. The simulator samples **whole rows**, over the base field for the first source and over \(E\) thereafter. The verifier folds those rows itself. It never gets a second independent opening of that physical source. A packed sumcheck mask gets its own encoding coins. Equal-height batches share positions, not random coefficients.

At a switch, the folded old encoding coins are carried as part of a new mask message. A single independent additional coefficient at exponent \(m+c\) masks the out-of-domain answer at \(\rho\). When \(\rho\ne0\), the pad is uniquely determined for any chosen answer and any old message and coins. Thus the simulator sends a uniform answer, then samples the old rows at the required sites. The switch mask itself has fresh encoding coins. This order leaves no constraint on the old coins beyond their disclosed rows. The bad event over three switches costs at most \(3/Q\). This would require a new argument if more evaluation points were used.

Let \(x\) collect the last folded source message and all carried mask messages, with their encoding coins appended. \(M\) ignores those coins. The public residual is \(t_*=M(x)\). Fresh \(z\) is uniform of the same shape. [The last step](../../third_party/plonky3/whir/src/pcs/zk/base_case/prover.rs) sends the fresh commitments, \(\mu=M(z)\), receives \(\gamma\), and reveals \(y=z+\gamma x\) including the encoding coins. The simulator does the following.

1. Choose labels for the fresh commitments. Draw \(\mu\) uniformly. The last packed sumcheck mask has a constant evaluation coefficient of one, hence \(M\) is nonzero. Obtain \(\gamma\) normally.
2. Choose \(y\) uniformly in \(M(y)=\mu+\gamma t_*\) by sampling all but one coefficient and solving for that coefficient. Choose all revealed randomness uniformly. This law is exact by translating the affine fiber for \(z\), for every possible hidden \(x\) with that target. Absorb the ordinary digest of the reveal.
3. At the sampled sites choose the carried rows uniformly as above. Fold the last source row with the public multilinear weights. For each component give the fresh opening as \({\rm Enc}(y)_i-\gamma\,{\rm carried}_i\). Concatenate the components in their fixed batch order. The common positions and the linear correlation between the two sides are preserved.

This proves a joint simulation in the idealized commitment game. One way to check the conditioning is to work backwards. The last reveal imposes only the already known affine identity. Paired fresh openings are deterministic given that reveal and the carried openings. Every mask's physical openings can be sampled independently of its message. Each out-of-domain pad can then be eliminated independently of the old coins, and each internal sumcheck transcript independently of its incoming relation. Continue up to the application and its early oracle. This also explains why sampling both sides of a paired opening independently would be incorrect.

### Representing the private oracles by hashes

In the programmable classical random oracle, use uniform digest labels at hidden nodes, program internal tags to bind their children and program a leaf when its row is first exposed. Labels, expansion order and programmed inputs are retained. For answers and the early vector use fresh secret 256-bit salts as described above. The WHIR MMCS hashes the canonical row under tag 11 and a pair of child digests under tag 12. Its leaves have **neither a salt nor a position in the hash**. Collision resistance alone would not prove hiding for them.

V3 assigns \(c=q_s+2\) random coefficients per physical column of each source and every packed or switch mask. Even given every open position, **two further distinct positions** have independent uniform rows by the Vandermonde minor. This applies after the backwards elimination above. When conditioning on the private message in this argument, condition on its input to the encoder, not on the encoder's private random coins. In particular, do not condition simultaneously on the privately carried copy of a previous encoder's coins. The switch pad and its encoding remove that dependence from the visible transcript.

For the fresh terminal rows, conditional on the reveal they are affine images of the corresponding still-hidden carried rows. Any last multilinear fold has weights summing to one, hence at least one nonzero weight. Exclude \(\gamma=0,-1\) at cost \(2/Q\). Zero could remove the hidden term, and minus one could cancel it in an equality with the same carried row. At different positions use the two-row guarantee. For a comparison between dependent encodings, eliminate later coins first. A later mask retains a full uniform evaluation even given the earlier message and its coins. A row of a fresh equal-height batch has independent carried columns before the affine transformation. Comparisons with the deterministic digest of public reveals count as ordinary known hash inputs.

Consequently an undisclosed leaf has guessing probability at most \(1/Q\) in this hybrid. Even a width-one extension row has \(Q\) possibilities. The first source has at least 32 independent base-field elements per row. Distinct hidden rows of the same serialized width, or a hidden row and an exposed row, can coincide only with the corresponding pair bound, subject to the exceptions just stated. If a pair of *visible* inputs repeats, the oracle must reuse its value. Charge accidental repeats of distinct private row sites as bad events. This includes a simulator choosing a row equal to a prior query when programming an open leaf. Internal hashes and salted rows have a separate 256-bit guessing or collision term. A deferred-decision coupling assigns the hidden oracle answers in the real experiment the same labels as in the simulated experiment until such an event. Adaptive selection of positions causes no extra conditioning before the first hit because the labels themselves were sampled independently. This is the reason for reserving two rows rather than exhausting the randomness at the last legal opening.

### Noninteractive simulation and reuse

In the same idealized random-oracle interface, compute the main hash chain normally on the simulated messages. For the two response-first Schnorr steps choose the 512-bit expansion first, compute its reduced scalar, form all five announcements with the common challenge, then program tags 40 and 41 at the resulting fresh state. This is the true conditional law of the two hash outputs and the response pairs, up to scalar sampling bias. It avoids assuming that an honest-verifier transcript can simply be published as a Fiat–Shamir proof. The five announcements contain fresh independent blinded points. Prior hits to those states, generator degeneracy, and state or domain collisions are bad events. Use the public challenge sampling, proof-of-work selection rule and serialization, including deterministic padding. The proof-of-work search must use only public state and independent scheduling coins in this model. The concrete parallel scheduler and the general-purpose PRG are outside the information-theoretic argument.

For \(J\) ideal successful sessions the application, out-of-domain and terminal exception probabilities sum to at most \(89J/Q\). This union counts 42 application points, three switch points and the two terminal exceptions. In addition to PRG, scalar and implementation/compiler terms, conservative birthday and input-guessing terms are of order
\[
 O((m+h)^2/Q)+O((m+h)^2/2^{256}),
\]
where \(m\) counts **all** relevant private and public hash sites across enrollment and sessions (including unrevealed leaves) and \(h\) counts outside oracle queries. These are asymptotic hybrid costs, not a concrete privacy rating. A fresh simulator state is used for every ephemeral oracle, with a persistent table only for the common registration and global random oracle. After any admissible transcript prefix the construction applies with the next public statement, giving sequential composition by induction. Private masks are not a finite reusable table of linear measurements. There is no specific 337-request cutoff. All accumulated losses still grow with the experiment.

In the deployed fixed-hash setting a simulator cannot program the real SHA-256 function to explain a pre-existing root. In particular an answer packet contains a stable salt and sibling hashes. The simulator reproduces these bytes under the setup and oracle model above. A verifier can link repeated IDs, see public tuples, check deterministic roots and see profile, lengths and public-coin-dependent openings. The packet contains no explicit moment intervals, exception locations, group count or search log. The verifier also has the fixed 1,011,400-byte public key. Do not send local service JSON or the private registration. Replacing SHA-256 by an arbitrary collision-resistant function would not preserve the argument. The upstream [hiding WHIR documentation](https://docs.rs/p3-whir/latest/p3_whir/pcs/zk/index.html) alone cannot establish privacy for this application.

## 9. What is established and what to check next

* Lean output covers the integer core, packing, lifting and scalar facts. It does not prove the probability theory, the implementation or the external correlated-agreement theorem.
* Mask checks exercise actual dimensions over the Goldilocks prime and exact small-field joint distributions. These are component checks. They do not implement a full programmable-oracle simulator against the production binary.
* Implementation evidence includes fresh packets, registration reconstruction, negative tests and separate public verification. Correctness tests alone cannot certify soundness or zero knowledge.
* A deployment claim needs an independent review of the same-set lemma parameters, the causal group and nested Fiat–Shamir reductions, the hidden-row programming argument under adaptive transcripts, and the equivalence of the analyzed transcript to the pinned executable. A stronger model without a trusted registrar needs an additional construction proof. A requirement to conceal refusals or timing needs separate service design.

Keep this transcript as the reference for that review. No preprocessed polynomial lookup has been substituted for the million gap cells. A future lookup protocol would need its own binding and simulation arguments, including index privacy and reuse.

