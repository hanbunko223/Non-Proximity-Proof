# Compact Moment-WHIR

The runner defaults to the compact prover and the center ordering. Use the [setup instructions](README.md) first. To compare both provers with the same order, slot budget and worker count, run these commands from the repository root.

```sh
python experiments/moment_order_whir/run.py sift --variant compact --order center --slots 65536 --workers 16 --tests
python experiments/moment_order_whir/run.py sift --variant original --order center --slots 65536 --workers 16 --tests
```

Replace `sift` with `gist` for GIST1M. For GIST in base order, use 131,072 slots. The variants share registration for a given dataset and order. They use separate binaries, result directories and transcript domains. Verify each proof with the matching variant and capacity.

| Interval slots | Original WHIR elements | Compact WHIR elements |
|---:|---:|---:|
| 65,536 | 4,194,304 | 2,097,152 |
| 131,072 | 8,388,608 | 4,194,304 |

These counts describe the witness domain. Measure time, peak memory and proof size separately in the run summary.

## Reusing the distance scan

The [C++ kernel](algorithm/kernel.cpp) already computes every squared distance. For a compact request it sends the signed difference between each distance and the cutoff to the local prover as a little-endian 32-bit integer. The [prover](src/protocol.rs) checks the cutoff against the returned answers and bounds each gap. Over-capacity replies omit the gap array so the next request can still use the pipe. The gaps stay out of the public packet.

Set `NAP_AUDIT_GAPS=1` to recompute and compare all gaps during a diagnostic run. Unset the variable for timing. The summary records `audit_gaps`.

## Grouped lookup check

For each interval slot, [packed.rs](src/packed.rs) splits ten lookup denominators into two groups of five. For each group the witness stores the inverse $Z$ of the product $P=\prod_i d_i$. For nonzero denominators, multiplying the product with one factor omitted by $Z$ recovers the corresponding reciprocal. This lets the prover evaluate a weighted sum over the same five lookup types using two inverse columns per slot.

$$
Z\sum_i \lambda_{t(i)}\prod_{h\ne i}d_h
=\sum_i\frac{\lambda_{t(i)}}{d_i}.
$$

After the witness commitment, the prover and verifier derive challenges for the lookup types, the two groups and the slot weights. A degree-seven sumcheck batches the two product constraints $ZP=1$ with the weighted reciprocal sums. The [final linear opening](src/linear.rs) binds the masked initial sum, the terminal mask and all twelve terminal wire values to the committed witness.

The sumcheck uses twice as many rows as interval slots. Each of the ten denominator wires and two inverse wires has its own random pad on a distinct row in the second half. A single nonzero wire there contributes zero to the Boolean product terms. At the terminal point each wire evaluation includes its own pad. Each round also uses eight fresh mask coefficients. This construction relies on the hiding commitment and the trusted registration assumptions of the benchmark.

Use `--tests` to check the grouped identity, polynomial evaluation, zero-denominator handling, gap decoding, capacity handling, proof frame size and rejection of modified transcripts. These are functional checks. They do not establish end-to-end security or zero knowledge.
