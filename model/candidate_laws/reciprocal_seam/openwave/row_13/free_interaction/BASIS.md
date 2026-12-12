# Which interactions can three ways of grouping the same nine reveal?

**Three partitions and 27 independent mixed phase advances suffice. Both counts are minimal in this comparison.** From them observers can predict all 378 ways to contrast two disjoint pairs among the nine holders. A cost at 6 and 7 together evades every such test on the original grouping. Separating those two holders into different triples reveals it.

[Calculation](basis.py) · [27 settings and signed predictions](basis.json) · [Independent replay](test_basis.py) · [Position comparison](README.md) · [Resolving both weak labels](FLAVOURS.md)

## Which readers and which changes?

Use fresh copies of the [uniform source](../uniform_source/README.md) on the complete Level 1 enrolment of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies contacts. The other measurements here are calculated. Supply the original colour tips, two strict services, coherent controls, c2–c6 and the common electric clock lift. Select neutral with the upper companion at 9. The prior herald has probability 1/108 on the admitted preparations.

| Layout | First triple | Second | Third | Selected advances |
|---|---|---|---|---:|
| 0 | 6,20,7 | 10,11,36 | 37,39,78 | 12 |
| 1 | 6,10,37 | 20,11,39 | 7,36,78 | 10 |
| 2 | 6,11,78 | 20,36,37 | 7,10,39 | 5 |

Change the assigned holders at delivery on the same tree. Use the closing pulses for the **receiving addresses**. The [release replay](../uniform_release/measure.py) runs the signed source and whole permutations and checks all 3,888 neutral outputs per collar per arrangement. Occupancy and charge measurements on matched copies identify the triple positions. Some new triples are disconnected. These are calibration preparations. No persistence or binding of those triples is presumed.

On continuing local records wait n comparisons after release. Choose two triples, each with one lower weak stock and two colours. Hold the upper site in the remaining triple fixed. Compare i versus j as the lower site in the first triple and k versus l in the second. For each fixed second choice compare an exchange of i and j with idle, using the [same compensated terminal transposition](../contrast_floor/README.md). Read two pointer angles separately for each final word. Take the exchanged arm with the lower initially at i against idle with it at j. Difference the phase changes from 0 to n between k and l. No internal word is measured before interference. Repeat on the three spectator settings. Each record here is a mixed advance assembled from these matched probabilities. It takes many copies.

## The reading and its precision

For raw signed thirds q, use a fixed symmetric coefficient H on the nine, in the convention that the pair contribution to the stationary work is

    Σ_{a<b} H_ab q_a q_b / 9.

In the tested law H is the grounded inverse of the graph Laplacian. Allow arbitrary additional one-holder terms. In the stationary clock the difference of four prices cancels every such term and gives 16 M/9, where

    M = H_ik − H_il − H_jk + H_jl.

Both charge changes have contrast −4. The signed mixed phase is −16 n M/54 modulo 2π. The calculation also tests what a different fixed H would give **if** it contributed to that same phase at the same conversion, with the controls and residual bounds retained. It does not infer the generator of the entire field step from its conserved work.

For every assignment the exact residual radius R is below 0.00175. The [oscillator calibration](../../row_04/quantum_flight/PROOF.md) and [frequency bound](../contrast_floor/measure.py) give a coherent amplitude norm at most r = R/6. Because the terminal pulse uses the difference of the closing columns, its net amplitude t equals the difference of two released amplitudes before free waits. Thus ‖t‖ ≤ 2r. Let x,y include both the wait and the ten free comparisons in the terminal test. Apart from stationary and repeatable programme phases the overlap is

    exp(i Im[x†t]) ⟨y | x+t⟩.

Its magnitude exceeds 0.9999993 by the bound 1 − 8r². Its phase error is at most 2r² + 3r². Subtracting the initial reading removes fixed programme phases. The four readings together contribute at most 20r², below 0.000001702 radian at every wait. The independent replay propagates all 26 moving modes on each of the 81 words per layout and checks both sign and visibility at counts 0 and 1.

Each selected |M| is below one on this chart. Starting at n = 1, use 16, 256, 4,096 and 65,536 on separate copies as in the position test. At 0.0001 radian total uncertainty per angle including the mode error, the next lift is unique since 17 × 0.0004 < π. Each selected M then has error below 10⁻⁷. This needs stable phases and sufficient statistics. Arbitrarily large unknown interactions could alias at the first reading.

## Why the counts and reconstruction hold

For a single pair of triples, changes have zero sum on either triple, a two-dimensional space on each. Hence only four independent contrasts occur. On three pairs of triples the rank is twelve. One or two partitions cannot reach 27.

Order the 36 distinct holder pairs. Each selected row of A has coefficients +1, −1, −1, +1 in the positions of M. Let U map nine numbers f to pair values f_a + f_b. U has rank nine since three vanishing pair sums force each of their three numbers to vanish. Every row kills U. This gives an upper bound of 27 real degrees of freedom. Equivalently at fixed total charge Q, adding this pair term changes work by Σ f_a q_a (Q−q_a)/9, an additive site price.

The exact reconstruction B = Aᵀ(AAᵀ)⁻¹ satisfies AB = I and BA = I − U(UᵀU)⁻¹Uᵀ. Thus it returns precisely the representative with all row sums zero. Its maximum absolute row sum is 27/4. The receipt fixes the selected rows after an exploratory search using rational pivots. Every other rectangular row w has **integer** coordinates wB with absolute sum at most 17. Products of measured unit phases raised to these integer powers predict the corresponding stationary phase even when the angles wrap. For lifted real inputs at the resolution above, all rectangle errors are at most 0.0000017. There are 3 pairings on each of 126 four-holder sets.

## A control and a remaining ambiguity

Insert the [clock control](../../row_14/common_origin/README.md) of 0.02 q₆ q₇ work per interval. In layout 0 at least one of those sites is a colour, so q₆ q₇ = q₆ + q₇ − 1 on every word. Its mixed phase vanishes. In layout 1 use (6,10) and (7,36). This raises M by 0.18. The one-record prediction shifts by −4/75 radian from **−0.231574 to −0.284907**.

The result concerns one fixed pair coefficient per product of charges. A cost triggered only by a lower at 6 together with an upper at 7 is invisible on every measured rectangle. The upper is always the fixed spectator or absent from that pair. Testing a changing upper against a changing lower could detect it. Higher-order or preparation-dependent effects also need other readings. A connected response can come from the shared field alone. It cannot establish binding on its own.

From the research root, omit `--archive` for the deposited enrolment alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.free_interaction
.venv/bin/python -B -m "$m.basis" --archive
.venv/bin/python -B -m pytest -q --pyargs "$m.test_basis"
~~~
