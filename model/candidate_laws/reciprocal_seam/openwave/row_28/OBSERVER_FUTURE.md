# What can observer 0’s decoded records prove about a horizon?

**We do not recommend a larger slice yet.** Observer 0 has a finite causal reading that can be represented in smooth 3+1 geometry. A horizon is a different statement: the boundary of the events from which a signal could **ever** reach this observer in its inside-out description. Two decoded comparison geometries can agree on an entire finite region, including its clocks and light paths, yet disagree about that boundary. A larger finite prefix cannot make that distinction on its own. An independent continuation theorem on the same law can.

## Recheck the same observer in the two cuts

The release is 20261203-electric-seams-v1 and the native address suffix of observer 0 is **1597151118**. Both archive manifests and central receipts verify. From the two indexed journals we read and match all 44 central facts through local version six. The saved productive order and its nonplanar chart give the same 171 individual causal comparisons on the earlier 19-event interval, including directions. This is a 3+1 compatibility test on a stated domain, not a global metric or proof that those 19 events alone single it out. The observer's journal versions are not proper time. [Exact recheck](observer-future.json) · [Observer causal reading](../../observer_tests/causality/CAUSAL_READING.md)

| Certified prefix | Distinct received origins | First reachable version outside the certified core | Does the receipt give a closed history? |
| --- | ---: | ---: | --- |
| Radius 3,000 | 13,113,716 | 3,001 | No |
| Radius 7,904 | 91,149,110 | 7,905 | No |

Neither cutoff is evidence of a physical barrier. The independent gate experiment already demonstrated that a service boundary can remove an origin from a complete journal and add it back without moving a station. [Two smaller-sphere gate controls](GATED_TAG.md)

## A proof of what the prefix cannot decide

Give the decoder a stronger input than just order. In a spatially flat expanding comparison, suppose the proper elapsed time on the central comoving observer's line and its smooth metric are known throughout the finite tested interval. In this comparison a radial null signal has comoving speed \(f(\tau)=c/a(\tau)\), so the future distance it could cover, starting at the cut \(T\), is \(\int_T^\infty f(\tau)\,d\tau\). On an unbounded flat spatial section, a finite integral bounds the comoving distance from which a signal can ever reach that observer. The proper horizon radius at that cut is the integral times \(a(T)\). This uses a clock on the decoded comparison, not a global native clock.

For an explicit control, extend the flat local chart with three different smooth futures. Normalize \(c=a(T)=1\) in this control and put \(u=\tau-T\). All future choices have \(f=1\) for \(u\le0\), and thus the same spacetime and every same-clock or causal reading before the cut. Let \(\psi(u)=s(u)/(s(u)+s(1-u))\), where \(s(x)=0\) for \(x\le0\) and \(s(x)=e^{-1/x}\) otherwise. One future keeps \(f=1\) and has no event horizon. The other two use
\[
f_H(u)=(1-\psi(u))+\psi(u)e^{-H(u-1)}.
\]
The switch is smooth and positive. For \(u\ge1\) the integral is exactly \(1/H\). During \(0<u<1\) the optical rate lies between positive numbers and is bounded by \(e^H\). For \(H=1/8\) the proper radius at the cut lies in **(8, 10)** in these comparison units. For \(H=1\) it lies in **(1, 4)**. Thus even restricting the control to eventual de Sitter behavior doesn't identify the radius. Within this flat comparison class, a different compatible decoded past can be joined to late tails with a smooth switch after the last observed event. These are identifiability controls among effective continuations, **not** claims that Reciprocal Seam realizes all three futures.

The Lean prefix theorem says that a decoder given identical records cannot assign different horizons. The stronger constructive theorem bounds the optical tail when an **independently proved** late expanding branch supplies \(0<H_{\min}\le d\log a/d\tau\le H_{\max}\). Integrating the exponential bounds then gives
\[
\frac{c}{H_{\max}}\le R_H(T)\le\frac{c}{H_{\min}}.
\]
Proving these bounds for the continuing description is substantive. Measuring a positive rate over a few appointments does not imply a future bound. [Lean observer readout and tail enclosure](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DecoderPremiseGates.lean)

## Smallest positive route on the decoded observer’s branch

Use observer 0's decided causal reading to identify the same timed signal and the same physical spherical section. A same-law derivation of the late vacuum continuation or its optical tail bounds can complete the *existence* step without observing the far future. If the selected branch is exactly expanding de Sitter, independently measure the proper radius of an identified ingoing null front at two distinct proper times. Equal radii imply the horizon radius on that branch. A static-clock and independently surveyed proper area comparison is an alternative. Either route still checks that **this horizon**, rather than an interior screen, has the calibrated Level 202 area. None requires choosing a new Level or fitting \(\Lambda\). [Formal horizon readouts and fixed-size result](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L127)

More slice data becomes useful only when a named calibrated comparison reaches its current certified edge, or when the same-law continuation theorem has a measurable input that the current slice cannot supply. The present gap is not the number of origins. Changing the vacuum amplitude alone also leaves the directional ratio unchanged in the standard BAO conversion. A separate native prediction for late clocks, bearings and wavelength comparisons is needed to explain any directional discrepancy. [Observer-side BAO test](BAO_OBSERVER_CHECK.md)

~~~sh
python3 model/candidate_laws/reciprocal_seam/openwave/row_28/observer_future.py --verify
(cd Lean && lake env lean ObserverPatchHolography/EinsteinBranch/DecoderPremiseGates.lean)
~~~
