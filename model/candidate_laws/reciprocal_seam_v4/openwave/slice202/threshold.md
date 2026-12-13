# Can moving receivers distinguish binding from a phase coincidence?

**They can exclude independent neutral fragments on the prepared guide.** The three upper signals give a conserved sign sum of 0.49625849. Every independent split reproducing the measured mean translation must give at least 0.51188. A second preparation at the same translation fails the test. The sign sum has no independent conversion to work.

[Two packets](threshold.json) · [Integer detector](threshold.py) · [Independent calculation](threshold_test.py) · [Path and priorities](guide.json) · [Route check](guide.py) · [Phase control](../transfer/alias.md)

## Start with a measured route

Follow the [central route](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261213-v4-r13952-01/observations/level202-r13952/level202-central-route.txt.gz) away from observer 0. Take holders 9,000 through 11,048 on this route, counting the centre as zero. The [manifest](receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Its seed is 2026120202. The supplier of the farthest report lies 13,952 enrolled steps away. Its shortest route visits these holders only once. Each lies beyond the old 7,904-step journal. Each neighbouring pair agrees on the service and priority.

On a fresh copy park the exterior, set zero field and prepare three neutral uppers among vacancies. The detector distinguishes occupancy even though the two choices carry equal electric charge. Use exactly the 2,048 measured consecutive contacts. All incident priorities enter the [registered local ordering](../../dynamics.py). The resulting sweep has seven local counts, waits included. Neither the release nor this preparation is inferred from the archived home reports.

Use the [open path identity](../calibration/INVARIANT.md) to put preparations and readouts in alternating order. For this path the analyser D has 20,967 half exchanges in 40 layers. The initial inverse can be prepared with three forward turns per inverse. Its cost and the terminal analyser's cost are separate from flight. The route checker compares each holder's incident lists in the two orders. Their equality proves that running one native sweep then D is identical to D then the two alternating layers. No global clock is needed.

## The relative frequency test

Use the [signed phase experiments](../transfer/branch.md). For an n-upper mode let the lower unwrapped frequency per sweep be

    Eₙ(p) = 2 atan(1/n) − 2 asin(cos p / √(n²+1)),     |p| ≤ π/2.

Read two sites farther along after every four sweeps. The relative frequency is Fₙ = Eₙ − p/2. Its minimum is at pₙ = asin(n/√15) for n = 1, 2, 3, since Eₙ′ = 2 sin p / √(n²+sin²p) is strictly increasing on this interval. The second branch is everywhere at least as high on it. For the three-upper mode p₃ ≈ .886077, the translating receivers see zero group drift and positive curvature. Compare its minimum against those of independently prepared fragments on their own minimizing branches. Even without demanding matching total momentum the two plus one difference exceeds .0083460 radians per sweep. Three singles give a difference exceeding .0106656. Each comparison uses the same three stocks, so a common phase per stock cancels.

These differences require the specified unwrapping. One-sweep phase measurements alone admit [two exact folded alternatives](../transfer/alias.md). Even the extra half-layer comparison can agree. An odd exchange sign on at least one disjoint active pair is a separate binary test. On the ideal low triple its probability is at most .11629. The ideal folded three-single channels require at least .75. On the finite aperture this bound holds for ordinary mixtures of the specified product launches. For coherent combinations of those truncated products, the [release-only bound](split.md) is 111/1024. The sign measurement uses supplied coherent idle and full-exchange paths with the route label erased. The charge of an upper equals that of a vacancy. Individual occupation probabilities also lack the phase comparison. The following conserved test also covers separated channels outside the named mode families.

## A finite measurement below the separated threshold

Use aligned positions 640 through 1,399. Write the three positions as (640 + 2m + p, …), where p is zero or one, 0 ≤ m < 300 and both successive vacancy counts are below 80. Use the [cell-normalized triple](../../research/strings/README.md#finite-relative-norm) at p₃, with the first position reduced to p, times

    wₘ = sin(π(m+1)/301) exp(2i p₃ m).

Round each real and imaginary component of the two factors separately to multiples of 2⁻³⁰. Normalize their product. Use the upper branch at the same p₃ as the control. Both packets have exactly the same translation readings. All settings, including the prepared phase, are supplied.

On separate copies take the [two local sign readings](../calibration/TRIO.md) on each triple. Add the first odd probability and twice the second to get Q. Compare a shift of all occupations **left** by two sites against the unshifted launch in two quadratures, erasing the route mark. The complex reading is Z = Σ conj(ψ(x)) ψ(x+2) with all three arguments shifted. Only the taper’s norm and one-cell autocorrelation enter the signs, since a local density shifts the first cell by at most one. The [independent check](threshold_test.py) rebuilds the rounded inputs using intervals, then checks all four sign sums with explicit permutations.

For the low preparation q = ⟨Q⟩ = .49625849 and Z = −.19998911 + .97974253 i. Let C be the translation multiplier |cos p|. Then ⟨C⟩ ≤ c = √((1 + Re Z)/2). The [independent-fragment theorem](../../research/tie_price/BOUND.md#independent-fragments) gives the decreasing convex floor S(C) = 2(3−√(5+4C)). Jensen gives ⟨Q_split⟩ ≥ S(c). Thus the observed pair of means excludes a wholly separated preparation, including mixtures. A probability error budget of .0001 on each of the three aggregate readings still leaves a margin above .01547. The high-branch control exceeds the floor. This failure of the test gives no diagnosis of breakup.

## How much must stay close?

A mean below the floor can include some separated weight. To bound this weight use the [two-gap partition and error estimate](../calibration/TRIO.md#turning-these-measurements-into-a-probability-bound). The unconditional floor is L(C) = 4(1−C)/3. Put G = S−L, and W = f₁² + f₂² for the first two partition weights. Then W lies between zero and one, commutes with C, and equals one whenever either vacancy count reaches R. Thus

    q + 3√2 π²/(R−2)² ≥ ⟨L(C)⟩ + ⟨W G(C)⟩.

The tangent to convex G at c₀ = .63245553 gives ⟨W G(C)⟩ ≥ G(c₀)⟨W⟩ − |G′(c₀)|δ. Indeed with z₀ = (−1 + 2i√6)/5 and unit translation multiplier z, the modulus inequality gives |C−c₀| ≤ |z−z₀|/2 + 10⁻⁸. Cauchy therefore permits δ = √((1−Re(conj(z₀) Z))/2) + 10⁻⁸. Using ⟨L(C)⟩ ≥ L(c) yields a lower bound on 1−⟨W⟩ and hence on both gaps staying below R at a selected stop.

| Vacancy cutoff per gap | Guaranteed fraction | With ±.0001 on each aggregate |
|---:|---:|---:|
| 80 | .370938 | .340782 |
| 120 | .548405 | .518249 |
| 200 | .637210 | .607054 |

On the infinite alternating guide these bounds hold at every aligned sweep because the sign and translation comparisons are conserved. A tag moves at most two sites per aligned sweep. On the actual finite route the packet and a two-site guard fit for 319 sweeps, **2,233 continuing local counts**, after alignment. The bound applies to each terminal measurement on a fresh copy. No uninterrupted trajectory through intermediate measurements is claimed.

This narrows the binding question for [OW-13](../row_13/README.md). These are identical neutral uppers. The named charged and neutral composites, their charge profiles and an independent energy or mass reference remain open. Changing the signal, the background or the detector requires a new comparison.

Run from the repository root with the downloaded run directory in `slice`.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
.venv/bin/python -B -m "$m.guide" "$slice"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.threshold_test"
~~~
