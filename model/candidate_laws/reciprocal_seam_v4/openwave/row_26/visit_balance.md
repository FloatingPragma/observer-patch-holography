# Can an entropy reading follow the moving source at every visit?

**No positive combination of the three action derivatives can give the full stationary entropy response while keeping the mean price unchanged at both switches.** There is a precise way to supply the missing constraint. At fixed positive gain, one additional multiplier of the measured switching work gives a unique balanced distribution in the stated family. This imposes a constraint on the preparation. The registered law needs no extra clock or work register.

[Price and sign records](visit_balance.json) · [Simulation](visit_balance.py) · [Interval checks](test_visit_balance.py) · [Finite comparison in Lean](Readings.lean) · [Remote observer test](../row_27/remote_work.md)

## The source and its action

Use the [neutral probe junction](../row_27/neighbour_phase.md) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to every address. Start with one colour, one neutral upper and two vacancies. All twelve placements include the matching electric writes. The recorded contacts supply the geometry of this simulation. The three visits in order are A on 917–925, B on 917–950 and C on 919–917. Each holder counts continuing records at all three visits, including any wait. Spectators and the exterior stay fixed.

For contact j, the holders record the sum of the three electric squares divided by 108 and add π/2 times the odd exchange rate across j on matched copies. This reads the mean of

    Hⱼ = diag(Σ E²/108) + (π/4)(I−Sⱼ),

where Sⱼ exchanges the labels and writes. This is angular work per count in the specified convention. Write A,B,C also for the corresponding exp(−i Hⱼ). The [source action](../../research/observer_clock/ACTION.md) on a visit of duration τ is the integral of i v† ∂v/∂t − v† Hⱼ v. At τ = 1 a line of the three-visit sweep F = CBA returns with amplitude exp(−iθ). By differentiating that product, ∂θ/∂τⱼ is the line's mean of Hⱼ immediately before j. The phase angle needs no turn choice for this derivative. Such interpolation is a mathematical calibration. The simulated sign and electric readings use only whole counts.

Let aₖ,bₖ,cₖ denote those three readings on line k. The twelve distinct return phases imply that a stationary preparation at the start of each sweep is a distribution p over the lines. The entropy considered here is that of a complete line comparison, −Σ pₖ log pₖ. A pair of holders can recover p from [responses on fresh copies](../row_27/remote_work.md). This register and a single contact's entropy have different domains.

**Reflection.** Swap 925 and 950 and complex conjugate, denoting the resulting antiunitary by X. Electric squares are unchanged. It sends A to B†, B to A† and C to C†. Thus Y = CX sends F to F† by conjugation. Simplicity implies Yv is proportional to v on every line. Consequently Xv is proportional to BAv. Reading H_A on v gives the same answer as H_B on BAv and hence on Av. So aₖ = bₖ. Put

    dₖ = cₖ−aₖ,       eₖ = (2aₖ+cₖ)/3.

At stationarity the B-to-C mean work is ⟨d⟩, the C-to-A mean is −⟨d⟩ and A-to-B gives zero. Mean balance at each switch requires ⟨d⟩ = 0. Net balance over a cycle holds automatically.

## A test over all positive weights

Require full support, and for every normalized stationary population variation require the first entropy variation to equal a nonnegative combination of the three price variations, with at least one strictly positive weight. Testing population transfers between any two lines forces

    pₖ ∝ exp[−β(aₖ + u dₖ)],   β > 0,  0 ≤ u ≤ 1.

Here β sums the weights and u is C's share. Common scalar additions to the prices cancel. This is a test of a proposed entropy interpretation, independent of any assumption of thermalization.

The mean of d is **strictly positive** throughout this family. It suffices to test u = 1, since each signed term dₖ exp(−βcₖ) becomes at least as large on multiplying by exp[β(1−u)dₖ]. The [Lean implication](Readings.lean) formalizes this reduction. To test that endpoint, let c₀ mean the lowest donor price and form

    f(β) = Σ dₖ exp[−β(cₖ−c₀)].

All three generators have equal trace. The electric sum is common and each exchange fixes two words. Hence f(0) = 0. The [directed intervals](test_visit_balance.py) give f′ > 0 through .1, f > .0001 on the partition of [.1,40] and f > .00025 beyond 40 using the gap to the other eleven donor prices. The checks rebuild each turn from one- and two-word blocks. Each normalized approximate line has residual below 2 × 10⁻¹² against its deposited sweep multiplier. The multipliers are separated by more than .003. Unitarity and twelve disjoint residual disks in dimension twelve give one true line per disk. The sine of the angle to that line is bounded by residual divided by the remaining separation. With generator norm below 1.6 the price error is less than 10⁻⁸. The sign proof allows 10⁻⁷ per price, retaining exact reflection and equal traces.

## One constraint that restores mean balance

At fixed β maximize S − β⟨e⟩ subject to ⟨d⟩ = 0. The unique maximum is

    pₖ ∝ exp[−β eₖ − γ dₖ].

Indeed the derivative of ⟨d⟩ in γ is minus its strictly positive variance. The lines span both signs of d, so there is exactly one root. Strict concavity gives uniqueness. The positive-weight result forces γ > 2β/3, since otherwise a root between zero and 2β/3 would have u ≤ 1. The coefficient of a is therefore negative inside the price combination. Reading γ as extra elapsed time would fail the preceding test.

For a numerical example take β ≈ .007505099 from the [isolated low pair](entropy.md). Applying this value to the junction is a supplied calibration. The interval test brackets γ between .018 and .021. The numerical root is .0194825974.

| Preparation | Mean at A and B | Mean at C | Colour at 917 before A |
|---|---:|---:|---:|
| Equal visit weights, γ = 0 | .664987470 | .664998179 | .249899630 |
| Constrained reference | .665018796 | .665018796 | .249923156 |

This colour frequency separates the prepared references if each absolute error is at most 10⁻⁵. The experiment supplies the line mixtures. It establishes neither their spontaneous preparation nor a common temperature. In the constrained family the entropy derivative includes γ δ⟨d⟩ and reduces to β δ⟨e⟩ on balanced tangents. Mean balance does not exclude work fluctuations. The [gravity test](../GRAVITY.md) requires independently identified regional stress, geometry and proper volume. A switching constraint alone discharges none of those identifications.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -W error -m "$p.visit_balance"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_visit_balance"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/Readings.lean)
~~~
