# Two ordinary colour comparisons test the signs needed for a gravitational prediction

**The five observers can isolate two parts of the proposed source with just two additional preparations.** One comparison selects the part invariant under a change of longitudinal frame. The other selects one direction of light propagation. A calibrated change of frame on each surveyed region would therefore let the observers test the two signs in the [equal-shell prediction](../row_27/equal_shells.md). The observer records give the input identities exactly. The interpretation of a directional setting as a change of physical frame is still open.

[Experiment](shell_signs.py) · [Data](shell_signs.json) · [Native checks](test_shell_signs.py) · [Finite inequalities in Lean](ShellSigns.lean) · [Averaging too soon](mixed_shell.md) · [Mixing components](snapshot_split.md)

## 2a · What to measure

Use the [same Level 4 release](contact_clock.md), observers 291–290–481–483–480 in that order, seed 2026120113, fixed exterior, release `20261203-electric-seams-v1`. The receipt pins the chart and manifest. A visits 01 and 23, B visits 12 and 34. Count each holder's continuing records from release. These are supplied trials with separate copies for each comparison and no prior interrogation. The letter order is physical holder order throughout. The analyser mirrors its addresses for B and reverses the velocity sign to compensate.

Use the [first replies, local repeats](stress_balance.md) and [eight local and remote comparisons](contact_tensor.md). E is energy, S longitudinal pressure and F longitudinal flux in guide units. Each difference denotes a difference of slopes at zero unlabelled admixture into the same correlated reference. Use the following three comparisons.

* **Target t** compares [ψ](stationary_pair.md) to the correlated reference.
* **Left L** compares the word 11222 at A to 11111.
* **Right R** compares 22211 at B to 11111. At release supply the inverse A turn on the desired word. The first visit is the ordinary A. The monochrome control is invariant up to a common phase.

Put l=(0,1,1,0,0), r=(0,0,1,1,0). An unlike product pair gives odd probability 1/2. At the specified visit the colour jump lies on the inactive link and both active pairs agree. The [local balance](stress_balance.md) gives E=S=l for L on A and E=S=r for R on B, with F=0. On the other visit the jump sits on an active contact. The trace reading E−S=2d at its two holders follows directly from the [exposure derivative](word_trace.md). A preserves its own active signs in the inverse preparation. This gives E−S=r for R on A and E−S=l for L on B. The full readings are in the receipt. For example F for R on A is (0,1,1,−1,−1)/4.

The target outer odd rate stays 1/3 and the inner rises from 1/3 to 2/3. Thus on **both** visits E=(l+r)/3 and F=0, with S=(l−r)/3 on A and the opposite on B. The pressure cancels only in the sweep mean. In the table below, C means L at A and R at B. K is the other comparison. Define T=E−S and N±=E+S±2F. These are longitudinal contractions, with the two signs referring to one fixed path orientation.

| Difference | T | N+ | N− |
|---|---|---|---|
| D = t − C/3 | 2r/3 on A, 2l/3 on B | 0 | 0 |
| J = t − 2K/3 | 0 | 0 | 2(l−e)/3 on A, 2(r−f)/3 on B |

Here e=N− of R on A and f=N− of L on B. In particular N+ of K is l on A and r on B. These identities also follow by inserting the two measured flux vectors. They require the order of the visits.

## One change of frame suffices as a test

For any measured tensor let A₀ be its energy at rest. A longitudinal frame at v=3/5 gives

    A₁ = (25E + 9S − 30F)/16,     F₁ = (34F − 15(E+S))/16.

This multiplies T, N+, N− by 1, 1/4, 4 respectively. Thus D must preserve its energy and flux, while J multiplies each by four. The receiver calculation uses [directional weights](stress_balance.py) at 0, −3/5, 3/5 and 15/17, the last corresponding to applying the same boost twice. For this check divide the weights by 1200 and retain the spare blank setting. Multiply the remote entropy slope by −4800 times the radius index divided by ln 2. The resulting moments give F = 4[A(−3/5)−A₁]/15 and F₁ = 4[A₀−A(15/17)]/15. The [check](test_shell_signs.py) compares both scalings at all three radii. Replacing C on A by 12222 fails. These are new combinations of the eight measured signals. The frame transformation in the weights is supplied.

## 2b · How to close the sign step on a physical survey

On each **same** surveyed radial cell, compare density ρ, radial pressure p and flux j in one fixed orientation. Use the same differences of readings, now in physical units. Transport the frame and the cell before taking differences. A change of time slice, a shift of which events are included or independent radial orientations without transport would require another calculation.

1. Check the energy and flux scalings for D and J on both visits. It would suffice to derive them from a linear map on the measured source that respects this one boost. Alternatively use separately calibrated rest and moving measurements on these differences. The held instrument must resolve departures from the imposed weights.
2. Check both ρ+p±2j ≥ 0 for C and ρ−p ≥ 0 for K relative to 11111 on the annulus. The latter is an extra sign on the longitudinal trace. Each control supplies a different check on each visit.
3. Use equal sweep weights for the same stationary radial reconstruction. Require the [proper-region correspondence for density and pressure](../row_27/clock_null.md), including its calibration and error bounds.

To see why this works put x=A₁−λA₀ and y=F₁−λF in the physical units of each difference. [The finite calculation](ShellSigns.lean) gives

    λ=1 on D      N+ = −8(x+y)/3,    N− = 2(x−y)/3,
    λ=4 on J      T = −2(x−y)/3.

For exact scaling the target's null contractions are one third of C's and its trace is two thirds of K's. Consequently both ρ and ρ+p are nonnegative for the **target change**. For errors |x| ≤ a, |y| ≤ b allow 8(a+b)/3, 2(a+b)/3 and 2(a+b)/3 respectively in addition to control errors. Energy scaling alone can miss a failure. For example (ρ,p,j)=(0,10,3) preserves its energy at v=3/5 and has two nonzero null readings.

An alternative across visits uses the two ordinary snapshots directly. The target energy vector is one third of their sum, and its mean E+S is one sixth of their summed E+S. A common linear map separately for each of these two quantities, the same on snapshots and averages, would transfer nonnegative ordinary readings. It can have signed coefficients. [Sweep positivity alone](mixed_shell.md) and [arbitrary mixing of the components](snapshot_split.md) both admit failures.

### From the signs to the two OpenWave readings

In the [equal-shell units](../row_27/equal_shells.md) the rest moments on t are (4,28,68) and pressure moments are zero. For either g=ρ or g=ρ+p take 5D₁−8D₂+3D₃ with Dᵢ=½∫(i²−x²)₊x²g dx. The weight vanishes below radius one and is strictly positive throughout 1<x<3. Both measured combinations are zero. With the signs established, both profiles vanish there almost everywhere. Require an absolutely continuous mass response with dm=x²ρ dx and no omitted singular source. Then m is constant and the measured means give m=16 throughout the annulus. For pointwise releases use a continuous pressure and the exterior limits at the endpoints, so p=0 there too. At finite resolution, if rᵢ ≥ −eᵢ in each cell and the positive weighted sum is at most d, the [bound](ShellSigns.lean) is wⱼ(rⱼ+eⱼ) ≤ d+Σwᵢeᵢ. A weak weight near an endpoint gives a weak pointwise bound.

With the remaining stationary geometry, area, matter, clock and light premises of that proof, the free acceleration slope at x is −16κ/(Lx²). The slope of the logarithmic interval ratio from L to 2L is 8κ and the bend slope is 16κ(√15−2√3). The unknown ordinary calibration is in κ. The [pressure control](../row_27/equal_shells.md#precision-and-a-failure-control) shows why the extra sign matters. This argument does not supply any of the missing identifications in [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

### One additional radius tests both failures

Survey a ball of **radius 1.5L**, on the same proper scale and with the same fixed-volume convention. The [rational checks](test_shell_signs.py) give two different tests at this one radius.

* For L on A a nonnegative density relative to 11111 requires D₁.₅ ≤ 21. Indeed each positive-part kernel is convex in radius squared. At 9/4 the chord between 1 and 4 gives (7×6+5×42)/12=21. The [sweep map](mixed_shell.md) extended unchanged to this snapshot gives 21+680/9867.
* For D on A, the mean of the energy readings at ±3/5 less the rest energy must be zero. This comparison is 9/16 of the ρ+p moment and eliminates flux. The [mixed assignment](snapshot_split.md) adds 7/120 to that moment and predicts **21/640** instead. It also changes the target rest moment from 14 to 14+7/120 when applied to both channels. With the two signed settings and rest each accurate to .008 on D, the combined error is at most .016. Two intervals about these exact alternatives then remain disjoint, before any further model error.

At this radius the five-address weights simply interpolate the old settings with coefficients 7/12 and 5/12. Their output is fixed in advance by the other two moments. Only an independent calibration could discriminate these assignments. Even then one fourth radius would test these alternatives, leaving general cell coverage to be proved.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.shell_signs"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_shell_signs"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ShellSigns.lean)
~~~
