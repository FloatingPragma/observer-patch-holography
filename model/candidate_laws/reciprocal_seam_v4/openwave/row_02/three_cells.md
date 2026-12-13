# Can six holders reconstruct an action and weigh the resulting mode?

**They can recover a scalar difference equation and distinguish its half-gap from its inertial energy.** Under the same two-count clock the two candidates for rest energy differ by about 37 and 334 parts per million on two charged preparations. The tested field settings change the gap of the same charge. A common energy shift is still invisible.

[Simulated records](three_cells.json) · [Decoder](three_cells.py) · [Independent matrices and controls](test_three_cells.py) · [Earlier slopes](two_edges.md) · [Short-contact calibration](one_calibration.md) · [Action programme](../../research/observer_clock/ACTION.md)

## Two local counts

Use holders 36 → 39 → 37 → 78 → 20 → 23 with priorities 4,24,21,23,15. Release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` supplies the graph and priorities. These are new simulated preparations. Enrol only this path. Each holder counts continuing records from release, waits included. The three within-cell visits precede both between-cell visits in the native schedule. Unlike the [longer guide](slow_release.md), no contact reordering is needed.

Number the six positions from 0. Put one lower at x among vacancies. On link j from j to j+1 use

    Fⱼ(x) = (f on even j, −3−f on odd j) + 3 [j < x].

Use f = −1 and 0 separately. Hold one colour at each of 1,2,3 **in holder numbering**, off the path. Route the remaining balance on a breadth-first tree of the complement of the five links, fixed across all six positions. The receipt gives the exterior and the code checks every outward sum. For the neutral reference use one upper, no holds and zero fields. Prepare fresh copies, retaining the link writes coherently. These choices and the phase reference are supplied.

* Start sharply at 37. Record the probability p of transfer to 78 at count one.
* On cells j = −1,0,1 prepare the same normalized two-position vector s in each with amplitude exp(i(π+k)j)/√3. Take s = (1,0) and k = ±π/2. At count two record the probability Y± that 78 has the charge or neutral marker. Copying the input position into an unread register makes the two readings equal.
* On independent copies with k = 0, .1, π/3, −π/3 project the central output at 37 and 78 onto the input s, for the three positive Z, X and Y rays. Count every departure as a miss. No eigenvector preparation or conditional normalization is used.

## Source and inference

For exchange g and electric price χ per squared third, moving right across an even link costs D = (6f+9)χ relative to staying. The next link gives −D. For the upper D = 0. Exponentiating the [local comparison](../../SPEC.md#the-local-comparison), strip the common electric and exchange phase. On the short positive contact branch put

    w = √(g² + D²/4),    p = (g sin w / w)²,
    b = cos w + i(D/2w) sin w = √(1−p) exp(iθ),    t = i√p,
    z = exp(i(π+k)),     U = [[b,t/z],[tz,b*]] [[b,t],[t,b*]].

This is the exact interior update for the central output after one sweep. Each of the three input cells contributes only within its own two-link causal range. U has unit determinant. Its phases ±ω and the fringe obey

    cos ω = (1−p) cos(2θ) + p cos k,
    Y+ − Y− = 4p(1−p) sin(2θ)/3.

The second identity comes from |U₂₁|²/3. For any unit determinant two-level rotation write U = aI + i v·σ with real coefficients and a²+|v|²=1. The three central yes probabilities are rᵢ = (a²+vᵢ²)/3. Thus

    cos²ω = (3 Σᵢ rᵢ − 1)/2.

This checks the prediction with independent inputs. Across all three preparations the reflected solution for 2θ gives cos²ω below .000005 at k = 0, where the readings give above .99438. All twelve checks agree with the short branch. The inversion uses the magnitude of the fringe. It does not select arbitrary winding numbers.

## A local action

Demodulate the common time phase and the alternating spatial sign. On a repeated uniform interior either component φ satisfies Cayley–Hamilton for U, hence

    φₙ₊₁,ⱼ − 2φₙ,ⱼ + φₙ₋₁,ⱼ = p (φₙ,ⱼ₊₁ − 2φₙ,ⱼ + φₙ,ⱼ₋₁) − μ² φₙ,ⱼ,
    δ = ω(0),    μ = 2 sin(δ/2) = 2√(1−p) |sin θ|.

One action in these units, up to an overall factor and boundary terms, is

    S = ½ Σₙ,ⱼ ( |φₙ₊₁,ⱼ−φₙ,ⱼ|² − p |φₙ,ⱼ₊₁−φₙ,ⱼ|² − μ² |φₙ,ⱼ|² ).

Vary the two real components separately with boundary data fixed. Only initial pairs related by the original first-order update describe the same two-component motion. Six holders test one interior sweep. The algebra extends to identical interior stencils. It supplies neither finite-end conditions nor an interacting quantum field or spacetime action.

A useful cancellation is **μ/√p = |D|/g**. The spatial coefficients inferred independently have ratio in [2.999993, 3.000007]. The factor three comes from the prepared electric gradients. For f = −1, u = √(p+μ²/4) = sin w gives g = √p asin(u)/u and |χ| = μ asin(u)/(3u). The intervals [.785398153, .785398174] and [.0092592434, .0092592751] predict all ten sharp 0–16 transfers using the [earlier calculation](one_calibration.md). Coherent port alignment still needs [another comparison](../onset/gauge_route.md).

## A rest-energy test that can fail

Measure k per two-site cell and phase per matched two-count sweep. Curvature on the positive branch gives m = 1/ω″(0) = sin δ / p. If δ represents the rest energy relative to an opposite branch and k is momentum, the squared conversion speed must be δp/sin δ. The registered neutral comparison is gapless and has limiting squared speed pₙ = 1/2. Even if finite accuracy leaves a small neutral gap unresolved, its squared group speed cannot exceed pₙ. Squaring the weighted mean in cos ω gives cos²ω ≤ 1−pₙ sin² k by convexity. Differentiate and take one-sided limits at the edges.

| f | p | Y+ − Y− | δ | m | Required speed squared, lower bound |
|---:|---:|---:|---:|---:|---:|
| −1 | .499966446 | .011786621 | .02500860 | .05001534 | .500018555 |
| 0 | .499698076 | .035296686 | .07502130 | .14999246 | .500167106 |

Both lower bounds exceed the neutral upper bound .500000011. Even allowing the errors below, δ exceeds m pₙ by more than .000000842 and .00002497 respectively. A larger positive half-gap alias at the same inertia only increases the discrepancy. This excludes the joint identification with this clock, momentum and neutral-mode speed. The physical signal speed and the relative rulers of other observers remain open. Adding .57 to the common electric price at each count changes none of the central probabilities, as checked separately.

The sensitivity calculation allows absolute error 10⁻⁸ per simulated raw probability. Bound 3|Y+−Y−| within 6×10⁻⁸, take extrema of 4p(1−p) including its maximum at 1/2 if crossed, and propagate monotone endpoints on the selected branch. The three-ray estimate costs 4.5×10⁻⁸. The code adds small rounding pads. This is conditional sensitivity, without a formal floating-point enclosure or a claim that finite trial counts attained those errors.

## What a unit convention would give

For the eV and kg intervals alone, round the lower phase down and the upper phase up to a grid of 10⁻¹² radians before conversion. This keeps last-bit differences in the simulated phases from changing the exported figures across numerical libraries. The comparisons above use the original intervals.

Use [the proposed clock](../../../../../paper/screen_microphysics_and_observer_synchronization.tex) and [physical calibration import](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean) **conditionally**. At one Planck time per continuing count the [conversion](planck.py) is ℏδ/(2tₚ). Use [CODATA 2022](https://physics.nist.gov/cuu/pdf/all.pdf) tₚ = 5.391247(60) × 10⁻⁴⁴ s and [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants). The two nominal half-gaps are 1.52664 × 10²⁶ and 4.57964 × 10²⁶ eV, with mass equivalents 2.72148 × 10⁻¹⁰ and 8.16395 × 10⁻¹⁰ kg. The receipt varies the readings at fixed nominal tₚ. Its standard relative uncertainty adds about 1.1 × 10⁻⁵ in the scale. Fitting 511 keV would require incompatible count durations of about 1.61 and 4.83 × 10⁻²³ s for the same charge. Neither inference supplies an absolute mass for a [catalogue entry](../rest_reference/energy_index.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$m.three_cells" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_three_cells"
~~~
