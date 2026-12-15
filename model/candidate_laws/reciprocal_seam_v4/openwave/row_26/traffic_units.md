# Which boundary answers predict the two entropy changes?

**The B binary drive reduces the shared information in a crossing at both ends, even though the target increases at B and stays fixed at G.** This sign holds for every deterministic grouping of the initial count and every nonconstant grouping of the signed change.

[Results](traffic_units.json) · [Calculation](traffic_units.py) · [Checks](test_traffic_units.py) · [Four independent changes](two_units.md)

## 2a · An answer shared across a cut

Use the [nine-holder reference](nested_screen.md) on Level 202, radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. On fresh copies per end, G counts the designated colour in GHI or B in BFA. Record the [sharp total](traffic_forms.md) N before DG and M after five continuing writes including waits. The exterior can record 3−N and 3−M on the same trial. These complementary projectors agree on the fixed total, including after the first question. Retain every result.

Let U=f(N) be public and W=g(M−N) be the crossing report. The exterior predicts W exactly. Its conditional information gain is therefore H(W|U). Group labels **after** both sharp totals have been recorded. At the blank, freeze the conditional price \(-\ln P_0(W|U)\). Its mean derivative is exactly
\[
 dH(W|U)=-\sum_{u,w}dP(u,w)\ln P_0(w|u).
\]
Use the five equally weighted preparations of [two units](two_units.md), keeping the label hidden until scoring. The difference between each arm's mean price and the pooled mean equals the corresponding derivative times \(\epsilon=1/6000\) because the probabilities are affine. This formula concerns a frozen log score, not a finite difference of separately fitted entropies.

Only DG or BC crosses the respective boundary. Given N, a change selects only the exchange term of the native turn, with weight 1/2. The same-count bin follows by normalization. The entire joint table can also be obtained by reading the initial names, then reporting the effect of the boundary swap with probability 1/2 and leaving them unchanged otherwise. The [test](test_traffic_units.py) verifies the ten effects on all 42 singlet columns. This equivalence need not survive another crossing.

## Four held slopes

The entries are derivatives **per unit** of \((X_G,Y_G,X_B,Y_B)\) at the blank, before multiplying by ε. Retaining both full labels gives \(H(M-N|N)=H(M|N)\).

| End | G binary | G ternary | B binary | B ternary |
|---|---:|---:|---:|---:|
| GHI | .125562 | .018489 | −.637953 | .002856 |
| BFA | .322666 | −.055896 | −.619285 | −.000399 |

* For each of 15 partitions of N and four nonconstant partitions of the signed change, the B binary slope is below −.195 at both ends. Thus every arm-minus-pooled log score in this comparison is below −.0000325 nats, while the targets are zero and +.00011552. Absolute errors below .000016 per mean resolve the sign. Any nonzero positive mixture of these scores with the setting recorded fails too.
* Instead ask for W=g(M). For all 15 × 14 initial and nonconstant final groupings per end, the two local slopes obey \(|h_X\ln3-h_Y\ln2|>.0006\). No single such score matches even the local ratio with any common gain. Errors below .0003 on each derivative preserve this separation. The code contracts rational count tables and encloses the logarithms with 160-bit interval arithmetic.

As a static control, N alone has blank probabilities \((8,12,6,1)/27\) and fixed mean one. Its entropy derivative is \(\ln3\,d\Pr(N=0\text{ or }3)=\tfrac12\ln3\,dX\). The two extreme bins together have weight \(p_s/2+p_m/4\) by common colour rotation. This misses Y. The [additional spin label](local_ceiling.md) does recover both coefficients.

**2b · Scope.** These are fixed membership comparisons. Fixed proper volume or an independently measured volume correction would be needed to test a physical boundary. The exclusion applies to these shared information scores proposed directly as the corrected area response. A different detector, including a coherent grouping before the initial measurement, or arbitrary processing of the complete distribution is outside the test.

Run the module `model.candidate_laws.reciprocal_seam_v4.openwave.row_26.traffic_units` with the repository Python.
