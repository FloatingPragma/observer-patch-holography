# What can be hidden in one clock bin?

**A smooth static ball with outward-decreasing density and each principal pressure bounded above by the density fails the joint test below.** The long signal fixes the possible lapse change to less than one part per million, while the proposed strength requires a positive acceleration at the rim. Accommodating both demands a very sharp change in the acceleration just inside the rim. A smooth example shows how a finite timing experiment can still miss it.

[Two preparations at a longer separation](../row_27/paired_lapse.md) test the thin layer below even when the observers keep different units. The result relies on an unchanged unit ratio across preparations.

[Calculation](rim_tide.py) · [Bounds and control](rim_tide.json) · [Checks](test_rim_tide.py) · [Scalar inequalities in Lean](RimTide.lean)

## The joint hypotheses

Use the same 1% preparation, calibration and error budget as [the forward strength test](flat_strength.md). In this simulated Level 1 follow-up on 0–16–12, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, keep the reciprocal area reading with zero offset, proper energy normalization, flat reference with at most two counts of extra delay, matched volume and static hypotheses there. The [alternative calibration](product_zero.md) is a separate test.

In particular require one static region with a regular centre, increasing area radius r, nonnegative density, radial null convergence, central minimum of lapse N and no unaccounted apparatus. Use a smooth interior joined to the static vacuum exterior at the **changed** radius R, with continuous N and proper radial derivative and no surface layer. Set u=GM/R. The forward result gives

    .00650855 < u < .017067.

Indeed u=(R★/τ)(x²τj)/k, where k=R/R★, j is initial inward area-radius acceleration at x R★ and 1 < R★/τ ≤ 2.5. No observed acceleration enters this estimate.

Independently [send twice](../row_27/long_tags.md) D=1,048,576 counts apart. The two statistical onsets at 12 have the same separation. Require exact equal-phase emission intervals on 0's clock, common proper tick units, first receptions localized to one bin, unchanged propagation and response lag, and negligible change in the geometry during the measurement. Then z=N(R)/N(0) < 1+1/D. More generally, if the differential lag is bounded by b receiver ticks, use z < 1+(1+b)/D. Only the counts are measured. The first probe itself changes the later match rate.

## A narrow region must have large tidal curvature

Let s be proper distance **inward** from the rim divided by R. Put f=N/N(R) and δ=(1+b)/(D+1+b). Central minimality gives f>1−δ throughout. The exterior solution gives

    f(0)=1,      f′(0)=−u/√(1−2u) < −a,     a=.006508.

Set L=2δ/a, K=a²/(2δ). Use the bound when L≤1. The available proper depth is at least one since y=dr/dℓ ≤1 by nonnegative enclosed mass. Suppose f″≤K while f′<0 through depth L. Then f′(s)≤−a+Ks. There cannot be a first stationary point before L since the upper bound stays negative. Integrating again yields f(L)≤1−aL+KL²/2=1−δ, a contradiction. Therefore somewhere **while f is decreasing**, f″>K. This uses an ordinary twice differentiable lapse on the interior, with a one-sided derivative at the rim.

With b=0 the required point lies at depth less than **.000294 R** and f″>22.2. At that point 0<f≤1. The absolute radial tidal component in static orthonormal axes is f″/(R² f). Its value must exceed 650 times the exterior rim magnitude 2u/R² using the unrounded bounds in the receipt. Even allowing one extra tick of lag drift forces R² times this component above 11. A constant receiver delay cancels.

The static identity Ric(n,n)=ΔN/N for the static unit direction n gives

    R² Ric(n,n) = [ f″ − (2R y/r) f′ ] / f > 22.2

at the point for b=0. This is the radial Laplacian on proper shells, with r decreasing inward. Now also impose the zero-background Einstein calibration including tangential stress. If each principal pressure is at most the energy density ρ, then

    Ric(n,n) = 4πG(ρ+pᵣ+2pₜ) ≤ 16πGρ.

Hence ρ exceeds **108 times** the radial mean 3M/(4πR³), since 12u < 12·.0171. This excludes every nonincreasing density with those pressure bounds. Indeed at such an outer point r/R ≥ 1−L, nonincreasing ρ would give ρ(r) ≤ 3M/(4πr³), less than 1.001 times the mean. The argument also excludes a bounded weak tidal field on this collar without using a pressure hypothesis. No density or tidal force was directly detected. The [Lean file](RimTide.lean) checks the scalar endpoint, sign and margin inequalities. The calculus, timing identification and gravitational identities are separate arguments here.

## A control that evades the finite test

Keep the nominal no-offset [control profile](flat_strength.md) for U=1/y, the matched volume and the energy integral. Write X=r/R. With n=262144 take

    log[N/N(0)] = (U(1)²−1) Xⁿ/(2n).

The lapse is increasing and NU is nondecreasing. The derivative at the rim is the vacuum derivative for every n. At this n, u≈.009735, z≈1.000000038 and the interior tidal magnitude times R² just inside the rim exceeds 2500. The profile imposes no dominant pressure bound. Its extreme stress is a mathematical control.

First consider sampling at the endpoints. Align starts for this example only. One-way travel on the rim clock lies in [1.4479,1.4624]. An inward message reaches 0 by its second sample. A response prepared at count m waits for B when m is even, so arrival at 12 is in bin ⌈(m+1−(m mod 2))z + flight⌉. The test checks all three return bins and both endpoints of the one-way interval for every long tag. The [sampled midpoint](echo_energy.md#how-sampling-changes-the-answer) also reproduces these bins. Through D+3 the clock drift k(z−1) stays below .040 for every appointment k. Each half-flight is at most .732, leaving room for the .165 relay allowance. Thus the original one-count resolution can hide this example. A later send at 2²⁵ would already miss its predicted bin under this timing rule.

For **one fixed static interpretation** with bounded differential delay and arbitrarily long equal-phase continuations, z must be exactly one. A central minimum and a positive outward derivative at an equally slow rim are then incompatible, even without an interior density profile. The measured finite horizon alone cannot establish that extension. Increasing the exponent with every new experiment would change the geometry being tested.

The exclusion concerns the simultaneous calibration of clocks, source, geometry and signal. It does not show that the law has zero gravity. Before treating the response as gravitational, the observers need an independently calibrated area and a light comparison tied to the same source, or a justified change in how the records imply those readings.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.rim_tide"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_rim_tide"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RimTide.lean)
~~~
