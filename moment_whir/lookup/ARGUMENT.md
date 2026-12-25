# Lookup argument for the optimized Moment-WHIR profile

This note analyzes `6442-2-6-468/lookup-21/ranges-v4-120` in [the measured code](src/protocol.rs). It describes the proof obligations and conditional theoretical argument. The [v3 review](../security/review/REVIEW.md) applies to a different transcript. We reuse its explicit model and some component arguments, without transferring its numerical accounting to the new implementation.

## Statement, witness and models

Fix the honest, private enrollment described in [v3, Section 1](../security/SECURITY.md). The database-specific public key contains a salted answer root in original row order and 245 blocks of 129 blinded Ristretto commitments in a fixed two-means order. The registrar certifies the permutation, contents, last-block zeros, original answer tree, association with the two public commitments and spread bound \(G=2{,}575{,}624\). The client pins this key and the program in advance. \(C_F\) retains the historical context. There is no new proof of tree construction.

The public statement is \((C_D,C_F,q,100,S)\). [Answer validation](../src/database.rs) checks 100 distinct increasing original IDs and vectors by salted Merkle multiproof. The verifier computes \(T\), the maximum returned squared distance, and \(h\), the count of returned rows strictly below \(T\). In registered order set \(g_i=\|x_i-q\|^2-T\). Soundness means no omitted row satisfies \(g_i<0\). Ties at the cutoff may be resolved arbitrarily.

The private certificate is a bounded cover of the enrolled order by consecutive intervals and their moments, with exception flags. The knowledge claim below concerns this **online certificate relative to enrollment**. Knowledge of every underlying registration secret or an entire database opening is a stronger statement and is outside the claim.

We use Goldilocks \(F=\mathbb F_p\), \(p=2^{64}-2^{32}+1\), its cubic extension \(E\), \(N=10^6\), \(W=2^{20}\) and \(K=2^{15}\). The model assumes fresh public coins in the interactive argument, binding and list extraction for the encoded oracles, the hiding linear-relation WHIR argument with its code-switch assumptions, and the causal algebraic group model with independent Ristretto generators as in [v3, Sections 3 and 6](../security/SECURITY.md). For the compiled argument we additionally need classical Fiat–Shamir knowledge preservation with the stated prefix ordering and programmable random oracles for simulation. The specific hash instantiation, software, scheduler and registration process are assumptions. We give no concrete security level, end-to-end compiler theorem, machine-checked extractor or production audit for this variant.

## 1. Bind the interval claims first

For each slot \(j\) the prover claims length \(m_j\), flag \(e_j\), first and second moments \(U_j,V_j\), and slack \(D_j\). Empty slots have zero length. The verifier enforces

\[
\begin{aligned}
 \sum_j m_j &= N,& e_j(e_j-1)&=0,&\sum_j m_je_j&=h,\\
 U_j^2-(m_j-1)V_j &= D_j,&
 U_j+2^{23}e_j &\in[0,2^{32}),&
 D_j&\in[0,2^{48}).
\end{aligned}
\]

[The layout](src/moment.rs) uses one 10-bit digit for \(m_j\), three digits of widths 11, 11, 10 for the shifted \(U_j\), and four 12-bit digits for \(D_j\). \(V_j\) is one base-field element. The **first** fresh salted RS root binds those eight digit columns, flags, \(V\), the 7,168 digit multiplicities and a 512-cell block containing both cubic terminal pads and all cubic mask coefficients. Only then are \(r,\nu\in E\) drawn.

Define \(b_{-1}=0,\ b_j=\sum_{t\le j}m_t\) and \(Y_i=r^j\) on \([b_{j-1},b_j)\). On the padded cube the virtual arrays are zero outside real rows except \(Y_N=P_Y\) and \(g_{N+1}=P_g\) for independent random extension pads. Their counterpart is zero in each such row. The [masked cubic sumcheck](src/gates.rs) proves

\[
 \sum_{i<W}Y_i g_i(g_i+\nu)=\sum_{j<K} r^j(V_j+\nu U_j).
\]

Here the product on the left is evaluated pointwise on Boolean indices. Sumcheck extends the two factors \(Y,g\) multilinearly and checks their product polynomial. For a fixed valid length vector, the authentic gaps and the interval assignment are determined independently of \(r,\nu\). If any claimed moment differs from its true residue, the difference is a nonzero polynomial in \(r,\nu\) of degree at most \(K\). The verifier must still authenticate both terminal factors at the same random point \(x\in E^{20}\). This is how the prover avoids committing all \(W\) entries of either array.

## 2. Private evaluation of the interval weights

Write \(\chi_x(i)=\prod_t (i_t x_t+(1-i_t)(1-x_t))\) with bits in most-significant-first order. Define \(L_x(b)=\sum_{i<b}\chi_x(i)\). Telescoping gives

\[
 \widetilde Y(x)=\chi_x(N)P_Y+\sum_{j<K}d_j L_x(b_j),\qquad
 d_j=\begin{cases}r^j-r^{j+1}&j<K-1,\\r^{K-1}&j=K-1.\end{cases}
\]

This includes repeated endpoints for empty slots. Split \(x=(x_H,x_L)\) into two halves. For \(b=1024a+c\),

\[
 L_x(b)=L_{x_H}(a)+\chi_{x_H}(a)L_{x_L}(c).
\]

The first term sums complete blocks. The second covers the partial block. The verifier builds two tables from \(x\) alone. The high table contains \((a,L_{x_H}(a),\chi_{x_H}(a))\) and the low table contains \((c,L_{x_L}(c))\), each indexed from 0 to 1023. The **second** salted RS root binds all private addresses and table outputs plus two histograms before any tuple coefficient or pole is sampled. This order allows the tables to depend on \(x\) while fixing every claimed read before the randomized membership tests.

An independent polynomial check enforces the residuals \(1024a_j+c_j-(1024a_{j-1}+c_{j-1})-m_j=0\), starting at zero. The range lookups imply all endpoint values lie in \([0,W)\) and lengths in \([0,1023]\). Their differences are far below \(p\), and \(1023K<p\). Thus these field equalities and the total \(N\) force an integer partition without gaps or overlap. A prover can use a different valid partition from the native heuristic. That freedom has no effect on exactness.

## 3. Five typed polynomial lookups

The protocol uses the reciprocal-sum idea of [Haböck, *Multivariate lookups based on logarithmic derivatives*](https://eprint.iacr.org/2022/1530.pdf#page=1). The high and low tables and the 10-, 11- and 12-bit ranges have separate poles \(z_t\) drawn independently in \(E\). The endpoint tuples are compressed with a fresh \(\alpha\) as \(\ell=A+\alpha B+\alpha^2 C\), with \(C=0\) for the low table. Range entries are uncompressed. Each family checks

\[
 (z_t-\ell_j)w_j=1,\qquad
 \sum_{j\text{ in family }t}w_j=\sum_{v\in{\cal T}_t}\frac{c_v}{z_t-\ell(v)} .
\]

There are ten reciprocal columns across the five families. All denominators on the public side must be nonzero. A zero private denominator cannot satisfy its product constraint. A random pole collision can make an honest instance unprovable on that tape.

For a false tuple, a collision with any distinct compressed tuple requires a root of a nonzero quadratic in \(\alpha\). Exclude those events over the fixed lists. If a read is missing from its table, the reciprocal difference has a pole with nonzero residue, equal to the multiplicity of that read. Each family has at most \(4K<p\) reads. Even malicious field-valued \(c_v\) cannot cancel this missing pole. Clearing denominators leaves a nonzero polynomial of degree less than the number of reads plus table entries. Sampling the pole after fixing both the reads and the multiplicities detects a false identity except for the field-root error. Sharing \(\alpha\) costs a union over collisions. Counts need no separate unsigned range assumption.

## 4. Authenticate the other terminal factor

The first eight coordinates of \(x\) address blocks of 4,096 rows. For each real block \(b\), decompose \(u_b=\chi_{x[:8]}(b)\) into the 24 bytes of the canonical little-endian representation of its three field coefficients. Write \(u_b=\sum_d\omega_d a_{db}\), with \(\omega_d=2^{8(d\bmod 8)}e_{\lfloor d/8\rfloor}\) in the extension basis. Define

\[
 Z_{di}=\sum_{b:4096b+i<N} a_{db} g_{4096b+i},\qquad
 \widetilde g(x)=\chi_x(N+1)P_g+
 \sum_{d,i}\omega_d\,\chi_{x[8:]}(i)Z_{di}.
\]

The final block has 576 live entries. There are exactly 98,304 projected cells. [Group authentication](src/artemis.rs) forms one gap commitment per block using the registered columns for \(\|x_i\|^2\) and the coordinates, query coefficients \(-2q\), and a public offset \(\|q\|^2-T\) on the live entries. Coordinates are biased into bytes on both sides, preserving distance.

The WHIR cap now fixes candidates containing \(Z\), all reciprocal wires, the earlier data and encoding coins, the quadratic masks and six mask residues. The group prover binds its six integer masks with Pedersen commitments and opening proofs before the rank challenges. Each test samples independent 26-bit vectors \(\lambda,\mu\) of lengths 24 and 4,096. For the **true** projection \(Z^*\) and authentic gap commitments \(C^g_b\), the masked IPA checks the projected commitment \(\sum_b(\sum_d\lambda_d a_{db})C^g_b\) against right vector \(\mu\) and masked value \(B=R+\lambda^\top Z^*\mu\bmod\ell\), where \(\ell\) is the Ristretto scalar order. The linear WHIR relation checks \(B=m+\lambda^\top Z\mu\bmod p\) using the same public integer and a committed mask cell \(m\).

The true integer projection has magnitude at most \(NG\cdot255\cdot24(2^{26}-1)^2<2^{107}\). Canonical scalar representatives leave at most three possible carries across \(\ell\). For each carry \(c\), agreement implies

\[
 \lambda^\top(Z-Z^*)\mu + m-R+c\ell = 0\quad \text{in } F.
\]

For a wrong cell this is a nonzero degree-two polynomial with its own monomial. The masks need no assumed cross-field consistency. For a fixed wrong candidate the rank error is bounded by \((6/2^{26})^6\) under the stated causal group assumption, before candidate, group, batching and compiler losses. The shared rank vectors within each test preserve the distinct monomials. The six tests use separate draws. After all group messages, one random power batch connects the six tests to WHIR.

## 5. Common opening and extraction

The [quadratic sumcheck](src/gates.rs) combines flag Booleanity, slack, exception charge, the telescoping terminal equality and the ten reciprocal products. Distinct powers separate slot residuals and fresh independent scalars separate families. It uses \(15K\) products in a \(2^{19}\)-site cube, leaving space for two independent terminal pads. In each masked sumcheck the initial sum and the terminal residual include the same committed univariate masks. A false fixed claim must either fail its linear check or change to a correct claim at a random round coordinate, incurring the usual polynomial root error of degree at most three or two.

[The linear relation](src/linear.rs) uses fresh coefficients after both application transcripts. It checks the two initial sums, mask evaluations, direct wire evaluations, both sampled code identities, group consistency, five reciprocal sums, coverage and the address recurrence. The cubic \(Y\) wire is enforced through the quadratic equality. A single hiding WHIR proof binds the resulting target. The prover materializes the linear form. The verifier factors its weights into slot powers, equality factors, small explicit planes and striped geometric sums. A Boolean five-bit suffix selects one of 32 lanes. The dense replay checks the alternate implementation.

**Why later witness choices cannot change the earlier claims.** Both [short-lived codes](src/seed.rs) have height 65,536 and 32 interleaved lanes with 256 random high coefficients per lane. Treat each root as binding a word with possibly missing entries. For each word fix the list agreeing at \(t=\lceil0.43\cdot65536\rceil=28181\) or more whole rows. The degrees are at most 10,735 and 11,583. With \(a=t/65536\) and \(\rho=\deg/65536\), we have \(a^2>\rho\). Selecting exactly \(t\) matching sites per candidate and applying Cauchy–Schwarz to the site multiplicities gives \(L\le\lfloor(a-\rho)/(a^2-\rho)\rfloor\). The lists have at most **12 and 31** elements. No unique-decoding assumption is needed.

Only after the main WHIR cap is fixed does the verifier draw 120 positions with replacement for each word. Deduplication preserves the all-hit event. A fixed main candidate whose corresponding re-encoding lies outside the earlier list agrees on all draws with probability below \(0.43^{120}\). The openings are Merkle authenticated. Row and lane powers sampled after opening compress their equality against that candidate, with a further low-degree batching error. Union over the main list. This binds the first list before \(r,\nu\), the second before \(\alpha,z_t\) and the main one before projection and quadratic tests. In the first cubic sumcheck the true terminal functions are already determined for each first-list candidate by the fixed enrollment and pads. The later proofs certify their evaluations. A union over prior candidates handles adaptive selection without conditioning earlier challenges on acceptance.

**Conditional knowledge argument.** Work first in the ideal classical oracle model with access to the committed words. By the list property for WHIR's linear relation, acceptance yields a candidate in the first WHIR source list satisfying the final linear equation, except for its proximity and folding errors. The argument needs the version where that list is fixed by the first cap and the relation may subsequently be chosen. We use the [v3 analysis of the switches and final reveal](../security/SECURITY.md) and its [Reed–Solomon proximity premise](https://www.math.toronto.edu/swastik/rs-proximity-gaps-2025.pdf#page=28) with the new shapes. Integer checks cover the new list thresholds, reserve rows and dimensions.

An ideal extractor can enumerate candidates by [Reed–Solomon list decoding](https://eccc.weizmann.ac.il/eccc-reports/1998/TR98-043/index.html) above the square-root agreement threshold. For an interleaved row, pack the lanes in a basis of a large extension of the symbol field and evaluate at the original field points. Packing commutes with evaluation, and equality is whole-row equality. Unpack the coefficient vectors, keep the required base-field shape and test the public final linear relation, including its target, against each candidate. Conditioning on no earlier bad event, every candidate passing that test satisfies the required component identities. Project any such candidate to its interval rows and recover endpoints by cumulative lengths. The public answer paths are already part of the proof. The knowledge conclusion follows for the registered cover without revealing it to the actual verifier. This argument uses an ideal word extractor or an extractable commitment compiler. Reading a handful of verifier openings alone cannot recover the witness.

The failure terms in this argument are additive over the stages. They include list and code-switch errors, missed inconsistencies in the two sampled words, tuple and pole collisions, polynomial tests on fixed lists, group extraction and cross-field projections, final random batching and compilation. In a parameterized family the sampling, projection and field parameters must grow to make those terms negligible against polynomially many attempts. The fixed experimental profile supplies no asymptotic theorem on its own. In particular we have not proved knowledge preservation for the exact new SHA-256 transcript against arbitrary provers.

## 6. Recover the integer statement

For each nonempty interval, \(|U|\le1023G<2^{32}\) and \(V\le1023G^2<2^{53}\) for the authentic moments. For \(e=0\), the decoded \(U\) is unsigned. A negative true sum of this size cannot have such a residue. Also

\[
 (2^{32}-1)^2<p,\qquad 1022\cdot1023G^2+2^{48}<p.
\]

Thus the slack check gives an integer inequality \(U^2\ge(m-1)V\). If some gap \(g<0\) in this interval, deleting it gives
\(U^2<(U-g)^2\le(m-1)(V-g^2)\le(m-1)V\)
by Cauchy–Schwarz, a contradiction. Empty slots contain no rows. Charge every row of each exceptional interval. The total number of charged rows is \(h\), and \(h\) authenticated answers already have negative gaps. Therefore every omitted row has distance at least \(T\). This is the existing [Lean integer implication](../security/Moment.lean) after establishing the cover and moment identities. The engineering profile can decline a certificate needing more than \(K\) intervals. Such refusal gives no conclusion about the query.

## 7. Successful-response zero knowledge

Use the stateful programmable random-oracle experiment of [v3, Section 8](../security/SECURITY.md). The simulator starts with the public setup and statements, with a consistent history of prior public openings. Its order is important.

1. Maintain the salted answer tree across queries. Program new branches consistently with the enrolled root and reuse recorded salts when a public answer recurs. Generate fresh commitment labels for the two temporary words and the hiding WHIR oracles at their respective transcript positions. The simulation assumes hidden enrollment randomness and no prior programming conflict.
2. For the cubic transcript, draw its masked total uniformly. In each degree-\(d\) mask replace the linear coefficient by the sum of the mask at zero and one, an invertible change of coordinates. Conditioned on those sums, the disclosed coefficients of degrees \(0,2,\ldots,d\) are translations of fresh uniform values times invertible powers of two. Draw them uniformly and let the verifier reconstruct the missing coefficient. At the terminal point the two independent pads have nonzero coefficients unless a path coordinate equals zero or one. The two wires can be sampled uniformly. This argument works on adaptive paths. Use the same procedure later for the quadratic transcript, with two separate pads in its unused final rows.
3. Build the public tables from the simulated cubic path. For each of the two sampled words disclose independent uniform **32-lane** symbols at the distinct positions, with fresh salts and consistent programmed Merkle nodes. Conditional on every low coefficient, the 256 independent high coefficients per lane span the at most 120 distinct outputs by the scaled Vandermonde matrix on nonzero sites. This remains true when the low coefficients include earlier masks or challenge-dependent lookup data. Sampled sites refer to random code evaluations. They do not reveal the private table addresses or multiplicities.
4. For each of the six group tests simulate Pedersen announcements by choosing responses and programming the Schnorr challenge. Sample each published masked scalar uniformly on \([3\cdot2^{107},2^{248}+2^{107})\). For every honest projected integer of magnitude below \(2^{107}\) there is exactly one mask in the draw interval \([2^{108},2^{108}+2^{248})\) for every retained scalar. Successful rejection sampling thus has a common law. Fresh blinds mask the folded cross terms. Simulate the final representation proofs response first. Use the real hash schedule for the ranks and power batch. The verifier never receives an unmasked projection.
5. Form the public linear target from the simulated messages. Use the hiding WHIR simulator for a valid linear target, with the same internal mask packing, one out-of-domain value per switch and two spare blinding rows per source and mask. At the final reveal sample a vector uniformly on the required affine fiber, including fresh encoding coins. Sample the carried openings and derive the matching fresh openings by subtracting the public challenge times the carried ones from the encoded reveal. These openings are correlated. Sampling independent pairs would give the wrong joint distribution. Salted rows, challenge programming, hash collisions and the work-nonce scheduling condition follow the same model as [the earlier review](../security/review/REVIEW.md).
6. Serialize the canonical proof with zero padding to 576 KiB. Retain only public history for subsequent requests. The simulator never uses the interval count, lookup addresses, projected cells, hidden vectors or private permutation.

This is a conditional simulation argument for honest successful responses, with fresh independent private coins and negligible bad events in the idealized family. It excludes timing, refusal, private service logs, randomness compromise, guessable deterministic commitments and inference from the answers themselves. The fixed public key is setup information. The packet contains randomized internal proof messages in addition to the statement. Its constant length alone cannot establish zero knowledge.
