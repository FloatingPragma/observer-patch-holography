# Four charge rates predict three exchange prices

**Keep Y vacant. Keep the four raw rates.** On the [fork](../row_27/fork_current.md) those rates recover two action differences even when the two on-minus-off responses alone suffer from neutral memory. On fresh neutral copies one local sign has an entropy slope fixed by the conserved total. Regrouping the same four labels can remove that slope.

[Calculated rates](fork_action.json) · [Reader](fork_action.py) · [Exact identities and calibration margin](test_fork_action.py)

## 2a · Same launch, different appointments

Use entry 1235, Level 202 r13952, seed 2026120202, shot zero of release 20261203-electric-seams-v1, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. Take u = 040440, v = 044040 and their 0↔4 complements ū,v̄. Allow arbitrary joint inputs in this span. Require matched frequencies of the four words between arms, equivalently equal marginal records on 123 and 456 separately. Let D be the frequency of v,v̄ minus that of u,ū.

On the [six neutral holders](../row_23/neutral_balance.md) ask for odd exchange on **fresh** copies. P is its probability on 34 at launch. A, B, C are the probabilities on 34 after one write and on 23,45 respectively after two. These last three are the upcoming active prices in units of π/2 radians per unit fractional exposure. Indeed differentiating a single contact gives iT†∂T = (π/2)Pₒdd, conjugated by its unobserved prefix. The exposures need never change during the free run.

For the conserved Q and [current J across 34](../row_23/neutral_stress.md) at release,

    Q = 5 + 4A,       A = P/2,       J = 4(C−B) − D,       B+C = 7/8.

These are operator identities on all four words. For example in each ordered pair the compressed A is [[1,−1],[−1,1]]/4 and B is [[5,i],[−i,2]]/8. Different pairs have zero cross entries. The tests multiply the dyadic turn matrices exactly.

## Read the two leaves without resetting Y

Attach the same positive visitor at X and use the fork's three-write period. The source changes above refer to the independent neutral trials. Ask for positive charge at X after one write and discard the result (**on**), or omit the question (**off**). In order take terminal hit rates at 1 after six writes on and off, then at Y after seven on and off. Count every attempt. Do **not** subtract on and off before decoding.

As in the fork proof, seat 6 is outside the causal past, so each effect has two blocks. In each block calibrate two columns from the four rates. Use half the difference of the ±i launches (u ± i v)/√2 and the full difference of odd minus even (u ∓ v)/√2, then repeat on the complements. Supply the same calibrated preparations on fresh copies. This gives columns −Im z and −2 Re z where z is each upper off-diagonal entry. Matched diagonals cancel. Thus the four-rate difference is M times the changes of J,P in each block, weighted by the block probabilities. Invert and sum across blocks.

* The calculated M has determinant −5.16458 × 10⁻⁸. Every entry of both decoding rows is nonzero. Omitting any one of **these four rates** fails even locally about I/4, where the four within-block coherence changes can vary independently.
* The test encloses the stored template inverse in maximum row-sum norm below 515. For entry errors ≤10⁻⁶ the inverse perturbation series has ratio ≤.00206. The two decoding row sums remain below 400 and 150, every coefficient above 1 in magnitude. For errors ε per target rate and δ per calibration rate, the input residual is at most 2ε+12δ since each coherence change in these units is at most 2. Multiply by the row bounds for J and P if the decoder matrix is in that neighbourhood. These are precision requirements.
* Choose the ±i pair on half the attempts and the complementary odd versus even pair on the others. The raw changes are (−.007214,.013174,.001459,.003226) rounded. They predict ΔQ = ΔJ = 1, hence **Δ(A,B,C) = (1/4,−1/8,1/8)**. The independent test includes coherent combinations across the two blocks.

## 2b · Which first law?

Here is a single-copy four-label test. First resolve P. If odd, read A at its appointment. If even, read the letter at 3 immediately. The first projector preserves the code. Since A compresses to P/2, its odd click is impossible on the even branch, and the letter there is fair. The four label probabilities are

    (P/2, P/2, (1−P)/2, (1−P)/2).

Pooling the first label against the rest therefore reproduces the unprobed A. At I/4 the labels are equiprobable and Q = 6. For binary entropy h in nats the exact identity is

    h(A) − h(1/4) = (ln 3)(Q−6)/4 − KL(Bern(A) || Bern(1/4)).

The entropy derivative of the label conditional on the pool is opposite, since joint entropy is stationary. Also (h(C)−h(B))′ = ln(9/7) J′/4 at this blank with fixed D. See [SignEntropy.lean](SignEntropy.lean) for the analogous binary calculation at a different blank.

Pooling instead by the first sign gives h(P) with **zero** slope, despite the identical calibrated Q. The one-to-three split counts detector labels. A compressed to the source obeys A² = A/2, so it cannot itself be a sharp rank-one sector there. The [finite first-law theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L136) still needs a physical modular split and normalized edge variation. No proper volume, boundary or clock rate is identified by the pooling.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.fork_action` from RER.
