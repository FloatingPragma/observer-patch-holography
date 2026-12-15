# Does the pulse give an independent range?

**The signed comparison gives a sharp two-bin pulse. Each channel taken after its own launch instead gives a plateau when pooled.** A finite timing test could distinguish two proposed clock laws, but it would need actual sends and receipts. The angular calculation supplies its own offsets.

[Sign calculation](../row_28/guide_current.py) · [Pulse receipt](angular_pulse.json) · [Reproduction](angular_pulse.py) · [Controls](test_angular_pulse.py) · [Finite sum in Lean](../row_28/GuideCurrent.lean)

## 2a · What the guide holders read

Use two supplied open 528-holder paths under the registered equal-charge colour turns, with fixed compensating exterior. Call the four central holders on each E262…E265 and D262…D265. Both preparations compare the all-1 reference with one coherent colour-2 mark on those holders in equal reference and marked amplitudes. The normalized mark profiles are (1,1,0,0)/√2 and (1,1,−1,−1)/2 respectively. These are calculated experiments on a supplied graph.

On matched trials from release, n sweeps mean 2n continuing local records, alternating the two disjoint matchings. Read local X or Y signs on fresh trials through n=130. Weight each path's signs by its profile and call the means Xᴱ,Yᴱ and Xᴰ,Yᴰ. On independent paths the sum of the two cross products has mean

    Xᴱ Yᴰ + Yᴱ Xᴰ = Im Wₙ.

Reverse the launch phase of just the E mark. Each E sign changes its mean to the opposite one. The difference between the two launch settings is h(n)=2 Im Wₙ. This is a local intervention contrast on the two central arrays. The comparison gives h(1)=−1 and vanishes at all other tested nonnegative lags. At sweep two the real part of this same difference is −1/4, so that sign setting still detects the launch. The test verifies the imaginary contrast with integer propagation of both pilots through all 130 sweeps. For the opposite operator order use h(−n)=−h(n) by conjugation. No holder counts negative elapsed time.

## What cancels and what arrives

For integer R ≥ 1 use equal weights qⱼ on j=−R,…,R, zero elsewhere. These offsets can represent midpoints of equal-area polar bands with axis projections j/(R+½). The matching and equal coverage are supplied. For composite lag t, take local lag t−j. The [shell identity](../row_28/GuideCurrent.lean) gives

    ordered      A(t) = Σⱼ qⱼ h(t−j) = qₜ₊₁ − qₜ₋₁,
    elapsed only C(t) = Σⱼ qⱼ 1[t>j] h(t−j) = −qₜ₋₁.

* Keep t>0 **after** forming A. The response is −1/(2R+1) at R and R+1 only. The negative side has opposite signs at −R and −R−1. The outward magnitude sums to 1/(R+½) and has centroid R+½.
* Keep each **local** positive lag first. C is −1/(2R+1) throughout 1−R…1+R. If the channel offsets were programmed launch delays j+R on a common schedule, all delays would be nonnegative and the plateau would run from 1 to 2R+1. No effect would precede its launch.

At R=64 and t=1 the first comparison vanishes because the j=0 and j=2 contributions cancel. The second gives −1/129. This distinguishes an ordered field response from the records of individually delayed local interventions. A causal interpretation of the assembled field requires a physical coupling of one source and a separate receiver to this comparison. The tape alone can be reused at **every** R. No motion between those stations has been timed.

**Coverage control.** The formulas above hold for arbitrary normalized offset weights. Positive A samples recover qⱼ for j≥0 by summing −A(j+1), −A(j+3), … through the support. They miss the negative offsets unless a correspondence such as reflection is supplied. For every symmetric coverage,

    −Σ_{t>0} A(t) = q₀ + q₁,       −Σ_{t>0} t A(t) = q₀ + 2 Σ_{j>0} qⱼ = 1.

Both sums over t use strictly positive lags, and j starts at one. At R=64 move all weight at ±2 to ±3 on the respective sides. The outward signed area, centroid and both original edge samples stay unchanged, but t=1…4 now give (−1,+1,+1,−1)/129. Early records test information the two peaks miss.

**Resolution.** The checks replay every R=1…64 for |t|≤R+2. If each plus probability is accurate to ε, errors in the two complex returns are at most 4ε and 4√2 ε by the profile norms. Both true return magnitudes are at most one. At ε=.0001 the absolute error on A or C is bounded by 2[(4+4√2)ε+16√2 ε²] plus the sum of absolute weight errors. With the latter ≤.001 this is below .003, less than half the 1/129 contrast. These are simultaneous accuracy requirements on the sign tapes and calibration. They do not assign sampling confidence or certify the accumulated inverse.

## 2b · How fine would a real two-clock test need to be?

Suppose the independent [one-clock](conformal_echo.md) and [two-clock](clock_transfer.md) proposals can use this pulse as a radial signal at optical distance d=ln 2. To test one clock requires an identified prompt reflection. Here use three identified one-way transfers, without a reflector. Prescribe exact central sends at optical times −2d,0,2d. These have equal central proper gaps in both alternatives. Calibrate one bin separately as d/(R+½). Allow each receiving time to lie independently within δ=d/(2R+1) of −d,d,3d in optical units, covering the two bins. This assumes fixed stations and includes all arrival uncertainty in that allowance.

Take Q, the first receiver gap divided by the second, on its own proper clock. The static clock is affine in optical time u. The flat diamond clock is affine in log f(exp u) with f(v)=(2v+1)/(v+2), by integration of 1/(cosh d+cosh u). Offsets and constant gains cancel. The lowest Q uses the latest first and last stamps and the earliest middle one. The highest uses the reverse choices.

| Supplied R | Static Q | Flat diamond Q |
|---:|---:|---:|
| 4 | .800…1.250 | 1.170…1.799 |
| 5 | .833…1.200 | 1.217…1.730 |
| 64 | .984…1.016 | 1.429…1.474 |

**R=5 is the first disjoint pair of windows for this timing allowance.** Put h=exp δ. The flat lower limit exceeds the static upper (R+1)/R precisely when f(2/h)^(3R+1) > f(8h)^(R+1), using f(1/v)=1/f(v). The left decreases with h and the right increases. At R=4 use h>1.08 to verify overlap. At R=5 use h<1.0651 to verify separation. Both windows nest as R increases. The test checks the powers rationally and integrates both proper clocks independently. The needed delay calibration, independent clocks and signal identity are open. Neither geometry is selected by the ordered pulse.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.angular_pulse"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_angular_pulse"
~~~
