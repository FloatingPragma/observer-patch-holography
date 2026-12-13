# Row 04 · A local test of a moving excitation

**The persistence claim.** On the [registered v4 range path](../../SPEC.md#three-terminal-comparisons), one prepared change of colour on an otherwise uniform colour background persists in free evolution. For every matched stopping count the observers can recover its private answer, still detect a spatial difference between neighbours and distinguish its motion from a frozen or location-marked signal. They need only local measurements on **separate launches** and a subsequent comparison of their written results. No receiver has to bring two copies together.

[What was chosen](DESIGN.md) · [Records](local.json) · [Calculation](local.py) · [Independent rotations](test_local.py) · [Scalar checks in Lean](Local.lean) · [All-tree identity proof](../../research/registered_persistence/README.md)

**[A separate calibration](two_colours.md)** starts with unknown local colour contacts. [Two common charts](../onset/two_charts.md) identify which part of the persistence proof needs only agreement about the two names. The [finite error test](../onset/chart_margin.md) bounds private recovery. This follow-up keeps the scope and the forecast of the held result.

## Exactly what persists

Use the [existing locality control](https://github.com/FloatingPragma/observer-patch-holography/blob/d7f16fcd357d67efc83cceb28fb52314f76964d0/model/candidate_laws/reciprocal_seam_v4/runner.py#L120-L136). Observer 0 prepares colour 2 or 3 against colour 1 at holders 16 and 12. All have identical electric charge. The two measured link readings in order 16–12, 0–16 are −1, −2 in thirds. The common exterior stays fixed. Use the archived priorities 6 and 25, and the registered repeated layers after release. Match observers' own continuing records, including waits. There is no intermediate position check, support pulse or choice of route.

For a simple picture, the observers place one distinguishable signal on a line of three stations. On some trials they ask who received it. On others they compare local signs to see if the alternatives for its location can still interfere. Finding one answer somewhere would pass even if someone had copied its location and destroyed the interference.

* **Identity.** The [two private settings](../../research/registered_persistence/README.md#what-the-observers-do) also test the sum and difference of the two labels. The answer is right with probability one, counting all receivers and failures. Every contact acts in the same way on both choices since all link charges agree. The proof applies at every separately chosen wait. Copying the private label to an unread record spoils half of the answers in the second basis.
* **Spatial contrast.** For the sharp input 2 or 3, the sum of the odd exchange probabilities on the two actual contacts is always at least **1/3**. A spatially uniform coherent signal gives zero even though it too has exactly one changed colour. The two settings use separate copies.
* **Coherent change.** At equal ages the comparison below is always zero. One sweep apart it is always **1/4** for the original endpoint launch. Freezing gives zero on both. Leaving an unread location mark at count two gives **1/4 at equal ages** for every count from two onward. That control can retain the private answer.

These three consequences concern the same preparation family. The motion comparison is a statistic of repeated terminal trials. No trajectory is inferred. The other two holders supply the background. No second moving constituent or partner is required.

## Four local settings suffice for the spatial tests

On each fresh sharp launch put the three observers in order 0, 16, 12. For this reading take colour 1 as the first local level and the chosen sharp input as the second. Record signs in the usual Z basis or in the sum and difference basis X or its quarter-turn Y. All choices mix only equal-charge levels. Supply a common calibrated chart. Collect all eight outcome frequencies for each of ZZZ, XXX, XYY and XXY. A missing or multiple excitation in Z fails the test. The predicted frequencies are in the [receipt](local.json).

Form a three-by-three array R from these frequencies. The diagonal entries are the probabilities that the minus sign in Z occurs at each holder alone. For i < j set

    Rᵢⱼ = (mean XᵢXⱼ − i mean XᵢYⱼ)/2,   Rⱼᵢ = conjugate(Rᵢⱼ).

Each mean is the mean product of two recorded signs with the third summed out. This gives the full comparison on the one-excitation space. Indeed XᵢXⱼ exchanges i and j in that space, and XᵢYⱼ takes i to i times the vector at j and j to its opposite imaginary multiple at i. Here i as a factor denotes the imaginary unit. The common links do not distinguish the three locations. These formulas would require additional terms if some locations came with different fields.

For two stops m,n use C(m,n) = (1−tr(RₘRₙ))/2. The array from a coherent launch is aa† for the three location amplitudes a. This reproduces the [age comparison](../../research/registered_persistence/README.md#is-the-whole-packet-still-changing) from classical reports. A full sweep is two layers. The first layer leaves the original endpoint launch in place. The second splits it equally. Comparing n with n+2 applies the same subsequent unitary to both preparations and preserves the squared overlap 1/2. The equal-age result uses purity. Marking the address at count two instead gives two equally weighted alternatives, hence purity 1/2. The same reasoning gives C(n,n+2) = 3/8 from the middle holder where both neighbours can exchange in the initial sweep.

For each pair form pᵢⱼ = (Rᵢᵢ+Rⱼⱼ−2 Re Rᵢⱼ)/2. For amplitudes a,b,c the odd probabilities are half the squared differences. Each exchange fixes the uniform vector, and the electric phase is common. Thus |a+b+c|² stays one for any sharp starting location. Summing all three p gives (3−|a+b+c|²)/2 = 1. The end-to-end squared difference is at most twice the sum of the other two. The two enrolled contacts must therefore contribute at least 1/3. [Lean](Local.lean) checks the scalar steps. The operator argument is given here.

| Matched count | At 0 | At 16 | At 12 | Sum on enrolled contacts | Equal ages | Two counts apart |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | .50000 | 0 | .25 |
| 3 | .50000 | .25000 | .25000 | .37500 | 0 | .25 |
| 22 | .01090 | .12531 | .86379 | .60544 | 0 | .25 |
| 37 | .08403 | .23496 | .68101 | .37989 | 0 | .25 |
| 1,024 | .75831 | .11785 | .12384 | .37101 | 0 | .25 |

These are calculated probabilities on fresh preparations on Level 1 wiring, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. They are outside the archived measurements and the [continuous Collider pilot](../../research/circuit_pilot/README.md). At most ε absolute error per diagonal or sign mean gives a Frobenius error at most √6 ε for R. The error in C is at most √6 ε + 3ε² by Cauchy–Schwarz and the unit upper bound on the exact Frobenius norm. At ε = .01 the two age predictions remain separated. The tolerance is a sensitivity calculation. No laboratory sampling accuracy is assumed.

## What this can support

The [test](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#L104) asks whether the released excitation persists. The [M5 precedent](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#L166) accepts a limited window and apparatus even with a size caveat. The [review of our earlier pin](https://github.com/openwave-labs/openwave/blob/main/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md) separately asks what fixed the decisive choices. The [maintainer reply](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) accepts a checked implication at the scope of its premises.

The excitation here is one propagating colour disturbance. The proof establishes its persistence under the closed registered rule with the stated preparation and readout. It permits a spatially extended signal and a coherent relay with the same response. It supplies no identification as an electron, binding energy, or all-time quartet size. The [four-charge result](../../research/switch_work/README.md) concerns a different source.

The range path and sharp launches were already used to test locality. The new joint criterion was chosen with earlier stability results known. All three source locations and both sharp labels obey the contrast bound. The identity and contrast tolerate any common exchange rate. Change from the sharp source requires nonzero transfer. The exact amount uses the declared rate. The [independent review](../consensus/REVIEW04.md) supports Demonstrated at this scope and forecasts ⚠️. It includes a new [three-stop inequality](../consensus/Window.lean). The reason for partial exchange, the closed sector and the supplied chart limit the forecast. The official mark and pin remain unchanged.

From the repository root, omit `--mounted` to use the deposited wiring only.

    python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_04.local --mounted
    python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_04
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_04/Local.lean)
