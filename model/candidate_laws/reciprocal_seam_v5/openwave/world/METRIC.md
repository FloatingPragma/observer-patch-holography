# What does the contact ruler leave undetermined?

**2a → 2b · Identification control.** Even granting a common radial length
per contact, perfect station clocks and null signals, the sampled ranges
leave the signed acceleration of a released neutral test body open. The
construction below varies a proposed interpretation of the same data.
The [v5 law](../../SPEC.md), inputs and output probabilities stay fixed.

[Calculation](metric.py) · [Exact checks](test_metric.py) ·
[Contact proof and return control](RULER.md)

## The actual inputs

Use job `20261216-v5-r13952-02`, Level 202, seed 2026120202, shot zero,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
For all seven receivers the first-report differences from 1557804352
give **4,3,2,1,0,1,2,3,4,5** on the [ten homes](../baryons/GUIDE.md).
[Radius.sandwich](Radius.lean) and the matching walks establish the
shortest contact counts. The return pilot is a separate preparation.

For an explicit local source candidate use the [occupied nine](../row_14/README.md)
with the tenth held. At count two record the squared rightward electric
reading on cut 4 in the original release. The first two entries of each
[bin](../row_14/profile.json) give the left cut and centre charge, so
their sum is that right cut in thirds. Its mean squared value divided by
108 is the link contribution U to the duration price in radians. The
N and P results are .02549199845 and .00692059453. Receipt rounding
contributes less than 1.1 × 10⁻⁹ per result. This allowance covers the
decimal storage of the simulated probabilities only. This test does
not identify U with gravitating energy.

## A conditional 3+1 comparison

To isolate the inference, grant a static spherical chart with the
stations on shells at their listed radii, unit radial ranges, and
clocks and radial null timings as in a flat reference. Keep each marked
station at its radius until a separate test body is released. Use this
same calibration on both preparations. These grants go beyond the
archive. They cover radial comparisons only. In particular, the other
contact lengths, the 1–6 shortcut and the seven journals are retained
as operational records, without assuming straight spatial trajectories
or fitting a spacetime to the entire contact graph.

In units of the granted reference let

    ds² = Ω(r)² [−dt² + dr² + r² dΩ₂²],     Ω = 1 + λ U F′(r)
    φ(r) = Σₖ (r−k)³ [1−16(r−k)²]₊⁸ / (6k),       k = 1,…,5
    F(r) = φ′(r)/r,     F(0) = 0.

Here [x]₊ is the positive part. The bumps are disjoint, vanish near
the centre and give a C⁵ metric. On their supports r ≥ 3/4 and the
bump factor and its first two derivatives are bounded in absolute
value by 1, 64, 3840. Hence |F′| < 20. For |λ| ≤ 1/20 and 0 ≤ U ≤ 1/3
the factor stays positive. λ is an arbitrary common comparison gain.
No measured strength enters it.

At every integer k, φ = F = F′ = 0. Thus all these comparisons agree.

* Clocks and sphere areas at the stations are unchanged. Conformal
  rescaling preserves null trajectories and their coordinate arrival
  times. Station clocks therefore also agree on the elapsed intervals.
* The proper radial range to k is k + λ U F(k) = k. Each intervening
  unit segment has its original length.
* Even the volume of each ball agrees **to first order** at λ = 0.
  The derivative divided by 4π is
  3U ∫₀ᵏ r² F′ dr = 3U [r² F − 2φ]₀ᵏ = 0.
  The code differentiates with respect to λU. Multiply that tangent
  by U for the derivative with respect to λ. Both vanish at the stations.

But F″(k) = 1/k² at k = 1,…,5. A neutral geodesic released from
rest has initial second derivative of proper radial range with respect
to its proper time −Ω′/Ω². Indeed Γʳₜₜ = Ω′/Ω, dt/dτ = 1/Ω at release
and dℓ = Ω dr. The station clock gives the same initial derivative.
Thus the receiver would infer **−λ U/k²** at every nonzero sampled
radius. Both signs and zero are allowed by this restricted comparison.
This is a statement at the sampled stations. It gives no vacuum field
equation or inverse-square profile between them. For example, an extra
clock at r = 9/8 would sample F′ = −1503/131072 and discriminate these
particular alternatives.

## What would settle the missing implication?

A finite theorem can supply the signed prediction from an independently
measured premise, even below direct sensitivity. For example,
[StaticMassFlux.mass_flux](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean)
requires the integrated clock-gradient equation and pressure balance.
[SourceWeighing.source_budget](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
also requires a common calibration of that flux and the material work,
including uncovered energy, boundary and residual terms. To use this
route, establish those hypotheses on the same preparation, fix the
coupling independently and transfer the resulting exterior flux to
the radial clock or motion reading. Electric cut balance and the
contact ruler alone discharge neither the clock equation nor that
calibration. A direct measurement of acceleration is optional.

From the repository root with project dependencies run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.metric"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_metric"
~~~
