# Can two pairs recover the signal with the third pair silent?

**Yes on all six directions.** Use only native signed axes, one bit from the sender and a later appointment. The three launches stay in the experiment. No one reads the third address, even in the price calibration of the other two. Every arm and every terminal outcome counts. The result concerns a signal encoded in charge and its electric write. Each lower remains at its original contact during the free wait.

[Design and initial miss](NATIVE_DESIGN.md) · [Work calibration](CALIBRATION.md) · [Schedule and detector](native.py) · [Predictions](native.json) · [Independent electric replay](test_native.py) · [Conditional sign bound](Signal.lean)

Use the [same three births and zero reference](README.md#keep-the-third-birth) on the complete Level 1 chart. The archive identifies contacts 1–3, 10–11 and 25–66, numbered A, B and C in that order. These later comparisons are predictions on simulated follow-ups. The archive contains no such detector readings. Release and source digests are in the [signed work record](calibration.json).

## One setting per question

Use the same [two-question method](README.md#what-the-owners-compare) in either direction. The earlier letter uses −Y as its signed Y and −X as its signed X. The later letter uses X as its signed Y and −Y as its signed X. Keep Z unchanged. This implements turns of π and π/2 by question choice and report sign alone. A sender reports its signed Y. To ask for X, Y or Z of the input, a receiver reads Z, signed X or signed Y respectively and multiplies the first two answers by the sender's sign. Pick the question before learning that sign. The receiver and sender compare matched local clock counts from the common release, with no booking or intervention until the endpoint.

| Contacts | First odd count | Chosen count | Guaranteed recovery | Simulated two-setting bound, worse direction | Six-input mean |
|---|---:|---:|---:|---:|---:|
| A and B | 383 | 34,816 | .88579 | .95468 | .970456 |
| A and C | 645 | 106,397 | .80488 | .89837 | .933576 |
| B and C | 459 | 11,463 | .81535 | .88813 | .926767 |

The guarantees are lower bounds on squared overlap including an arbitrary reference. They require the [common address-preserving process](README.md#why-two-ordinary-settings-suffice), vacuum, calibrated axes, zero incident mean, accurate clocks and the specified price precision. The last two columns use the full optical calculation. They carry no sampling claim. Both A and B here label contacts, independent of which sends.

## Choose the appointment before using the return

On separate copies the [signed work readings](CALIBRATION.md) give the matrix G of stationary prices to 10⁻⁸ per entry under the specified error budget. Each entry needs only the two named signs and one terminal bill. The three contacts all participate across the calibration, with no conditioning on an unread charge. For pair i,j, take the nearest integer to each odd multiple of 6π/|Ĝᵢⱼ| up to 262,145. Here the hat means the measured estimate. On this grid choose the first count whose lower bound exceeds .80 in both directions. No optimization over the optical response. An error in the estimated price enters the bound at the count actually chosen.

For each i use rᵢ = 0,1,2,3 quarter turns. Conditional on move bits y at j and z at the spectator k, the estimated signed Y angle relative to its target is

    θ = −n(Ĝᵢᵢ + 2y Ĝᵢⱼ + 2z Ĝᵢₖ)/12 + (rᵢ−1+2y)π/2.

Take its absolute distance to a multiple of 2π. The code encloses π between 3.14159265358979323846 and the next unit in that last place. With common launch power ceiling P, add (1+2y+2z)(P+n×10⁻⁸/12) to this distance to obtain d. The self and two cross phases obey the stated bound by Cauchy applied to the [residual displacements](README.md#appointments-fixed-by-charge-prices). The contrast magnitude is between 1−2P and 1. Hence the signed contrast with the partner sign included is at least min(c,(1−2P)c) with c = max(−1,1−d²/2).

Average these bounds over the two spectator choices, giving u₀ and u₁ for each contact. A sender contributes (u₀+u₁)/2. A receiver contributes min(u₀,u₁) since the true signed product minus the absolute bias is the smaller of its two partner-conditioned contrasts. [Lean checks this step](Signal.lean). Halve the sum of sender and receiver contributions and use the worse direction. Choose the best of the sixteen sign combinations by this bound, breaking ties in order.

## What the first calculation missed

With P = .04 the A and C bound reached only **.79608** at its best, count 176,038. The other two pairs cleared .80. The independent calculation with individual power estimates had already suggested feasible waits. We kept the original miss and repeated the same rule with a single tighter ceiling proved on this chart. The stronger calculation changed the selected wait for A and C. It made no change to the preparation or detector.

Let C now denote the oriented face boundary, H = CᵀC and A the diagonal matrix of face areas. The [rational pivot check](../released_memory/measure.py) bounds the nonconstant eigenvalues λ of T = A⁻¹ H between 1 and 9. Write ν² = λ(1−λ/36). For a row w of C the launch power is the sum of squared transverse edge projections divided line by line by 4ν. For a polynomial f, the corresponding weighted sum with weights f(λ) is

    w f(T) (H + 11ᵀ)⁻¹ wᵀ.

Indeed for A-orthonormal face eigenvectors v the projected edge weights are (w v)²/λ. The inverse here solves H x = wᵀ up to the constant gauge, which w kills. Set D = I−T(I−T/36)/4. Its nonconstant eigenvalues have absolute value at most 109/144. Expand (1−d)⁻¹ᐟ² / 8 through degree 23 in that argument. All coefficients before division by eight are at most one. Bound the omitted tail by (109/144)²⁴/(1−109/144) times the unweighted projection divided by eight. Exact rational arithmetic gives upper endpoints .0242607788, .0369532847 and .0369482437. **P = .037 works for all three.**

## Where it can fail

The first odd appointments with these discrete choices have two-setting bounds below .643. With the selected waits but no report, the mean over six inputs stays below 2/3. Suppressing mixed stationary work while retaining the optical radiation gives means below .510. Recording a location prematurely can preserve all calibration prices and erase a phase. The calibration and the coherent comparison are both needed. Unknown static gradients require the single-contact offset check in the calibration. These results do not identify intrinsic running on OW23, free transport of a material stock on OW04 or a common external clock.

From the repository root reproduce the work calibration first, then run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.material_signal.native --mounted`. Omit the flag for the deposited chart. The independent test integrates each electric step through the longest appointment. All rounded model probabilities are checked separately from the exact clock, axis, polynomial and price bounds.
