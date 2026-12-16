# Four local observers can reconstruct the same steady source

**Six local labels and one additional yes or no comparison suffice.** Each of holders 2, 3, 4 and 5 can predict every measurement on the same steady preparation. One of those predictions is the full guide entropy. Two preparations can differ by **ln 2** in that entropy even when every smaller region has identical statistics and the conserved exchange is unchanged.

[Exact reconstruction](shared_source.py) · [Probabilities and predictions](shared_source.json) · [Independent checks](test_shared_source.py) · [Lean proof](ComplementSign.lean) · [Complementary charged reader](probe_rank.md)

## 2a · What each observer needs

Take the six [named holders](offset_inputs.json) in order on each of entries 1235, 1544 and 21352 at Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The names and priorities come from the archive. These are simulated experiments with supplied repeat preparations and calibrated readers.

1. Prepare any steady three-upper source on the twenty neutral words. Steady means that B=(23,45) then A=(12,34,56) returns the same probabilities for every test. Start at 0 just before B. Each observer counts its own continuing records. Use separate copies for each observer and instrument.
2. Retain the local letter 0 or 4 at counts **0,1,3,4,5,7**. Do nothing at 2 and 6. Include all 64 possible strings. Measuring and subsequently discarding an outcome is a different experiment.
3. On fresh copies, compare the three simultaneous exchange signs on A after B. Report yes when their product is positive. Alternatively the observer can use its [own side neighbour](visitor_echo.md) and the fifth +1 return on otherwise unmeasured copies. In that version four teams can work without sharing the sign reading.
4. Predict the sixteen strings of holder 1 at 0,2,4,8 on new copies. The replay compares all sixteen probabilities on eleven preparations. The four observers agree to 10⁻¹¹ in this numerical check. The proof below covers the whole steady family.

## 1 · Why this is sufficient

Write U for the simultaneous interchange of 0 and 4 in every word. U commutes with all neutral turns. For any local letter projector L, LUL=0. Once the first sharp letter is recorded the difference proportional to U vanishes even within each branch. No further adaptive choice can retrieve it on that copy. The same holds before that reading after any neutral turns. See [`steady`, `blind` and `history`](ComplementSign.lean).

On the [steady family](../row_23/neutral_balance.md) including normalization there are 22 real directions. The 64 effects have exact rank 21 there. U is therefore the **only** invisible direction for this schedule. For the three signs, the product S swaps all three pairs. Exactly eight words have opposite letters in each pair, hence tr(SU)=8. Omitting even one pair gives zero. The additional effect (I+S)/2 raises the rank to 22. Equivalently, the [fifth charged return](probe_rank.py) has pairing greater than .011 with U on every registration, also sufficient.

**Minimal number of labels for one fixed schedule plus one bit.** Twenty of the directions are even under global letter interchange. Complementary strings have equal responses on that subspace. Five labels can provide at most sixteen such rows, and one extra bit adds at most one since normalization is already included. Six are necessary. Six consecutive readings from 0 give rank 19 or 20 before the bit. Skipping count 5 and using 6 instead gives 21. The schedule above uses one more write for better error tolerance. The [direct exchange comparison](../row_23/local_total.md) answers a narrower question and permits multiple schedules.

**Resolution.** For the sign version the rational left inverse from the 65 probabilities to the Hermitian prediction table has every column shorter than 79 in Frobenius norm. Thus errors with sum of absolute values δ contribute less than 79δ to that norm for δ>0. For a binary prediction multiply by at most √20. The entropy check below uses its own probability margin. In the visitor version first set the unknown sign rate to 1/2. Correct the table by U times the residual of the visitor probability divided by its pairing with U. This can magnify the residual by up to 1/.011 in that coefficient.

## 2b · Which entropy can agree with a change of area?

For |t|≤1 the finite prediction table ρₜ=(I+tU)/20 is positive and steady. Every proper reduction agrees with the uniform preparation. Tracing out even one letter erases U. In particular, the conserved exchange Q is 4.8 throughout. The triple yes probability is 1/2+t/5. Errors smaller than .1 distinguish t=0 from t=1 on these alternatives. The two tenfold eigenvalues (1±t)/20 give, in nats,

    S(t) = ln 20 − [(1+t) ln(1+t) + (1−t) ln(1−t)]/2 .

Thus S(0)=ln 20 and S(1)=ln 10. At t=0 the first derivative vanishes. At t=1/2 it is −ln(3)/2 despite zero exchange response. The entropy here is the spectral entropy of the reconstructed finite preparation. It differs from the Shannon entropy of the recorded strings.

The [sharp one-bit bound](bit_range.md) covers every steady preparation with the uniform exterior at both appointments. The [comparison with an arbitrary common exterior](exterior_pair.md) can exceed this bound.

### Can even the entire spectrum of the preparation determine Q?

**No.** Apply either [matched change F or R](profile_area.md) as the difference Δ between two other steady preparations. Each change preserves the common exterior at both appointments. Here the common exterior need not equal the uniform blank's. In a simultaneous eigenbasis of the sweep and Δ let the eigenvalues of Δ be dᵢ. Set sᵢ to the sum of dₖ for k strictly before i and let

    pᵢ = 1/20 + sᵢ − mean(s).

Give the two preparations weights pᵢ and pᵢ₊₁ cyclically in the same basis. They are steady, their difference is Δ since tr Δ=0, and they have identical full spectra. The range of s is at most half the sum of |dᵢ|, at most √20 ‖Δ‖₂/2 with the Hilbert–Schmidt norm. This is below 1/20 on both tested changes. All weights are positive.

In both cases the [crossing yes rate](crossing_bit.md) changes by **1/6144**, giving ΔQ=1/1024. Per-rate errors below 1/12288 distinguish the two alternatives. Somewhere on each connecting segment the derivative of the full entropy vanishes by equal endpoint values, although the derivative of Q stays 1/1024 per unit of interpolation. This does not select that point as a physical vacuum.

**Consequence for the gravity test.** A fixed proper subregion, the whole source and an observer's finite transcript can give different entropy changes. The full reconstructed entropy alone cannot predict a nonzero displacement between equal enclosing apertures, since all four reconstructions agree. The uniform example also precludes converting arbitrary finite entropy differences to exchange or rest mass. It leaves open first-order stationarity for the physically identified regional entropy and area. [Testing every individual holder subset](regional_null.md) also excludes that regional interpretation at the uniform reference. The [shifted-ball comparison](profile_area.md) needs a specified regional algebra, its reference, and an independent physical area reading on these same preparations.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.shared_source`. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ComplementSign.lean`.
