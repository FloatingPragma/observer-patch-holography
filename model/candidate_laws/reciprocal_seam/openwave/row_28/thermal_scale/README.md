# A thermal comparison one face from the horizon

One [upper bound on the entropy response to a stress change](PULSE.md) could suffice on the static round branch. It requires a positive shell average throughout the patch and the complete calibrated observer algebra.

The [threshold experiment](../clock_transfer/README.md) tests the one-face deficit without resolving individual modes. The c5 comparison and proposed thermal clock assignment give disjoint click rates under the specified conditions.

**An area difference can put a Level 202 prediction in a measurable range.**
If two stationary instruments independently survey proper shell areas one
and two unit faces short of the full chart, their local inverse temperatures
on the proposed horizon branch must differ by a factor √2. The two existing
beacon hands fail a necessary frequency comparison for this assignment.
No thermal counts are available on either beacon.

## Which temperature determines the geometry?

Use light-distance units with ℏ = c = k_B = 1. An equilibrium detector
with proper gap ω reports inverse temperature β = log(down/up)/ω from
transition rates on matched preparations. Require a common equilibrium
for the relevant probes and an independent physical gap calibration.
The [finite KMS identity](../../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean)
and [horizon split](../../../../../../Lean/Thermodynamics/HorizonThermalitySurface.lean)
leave a physical time scale and horizon identification as inputs.

Here is a sufficient test that does **not** assume constant curvature.
Use the [regular static round branch](../vacuum_identity/README.md)
with radial null Ricci zero throughout, angular null Ricci T ≥ 0 and
a smooth simple outer horizon at R. The radial condition gives
f = U² = q², with central lapse one. Require that the detector reads
the regular horizon temperature, β₀ = 2π/κ, βᵣ = q β₀,
κ = −f′(R)/2 > 0. This normalization follows if the equilibrium
imaginary-time period makes the Euclidean continuation smooth at R.
The radial plane there has metric dρ² + κ²ρ² dt² to leading order.
A fitted Gibbs ratio alone supplies no such regularity.

At **any one interior shell** of proper area Aᵣ = 4πr², r > 0,

    βᵣ² + π Aᵣ ≤ β₀².

Indeed J = r(1−f+rf′/2) satisfies J′ = r²T ≥ 0 and J(0)=0.
At the horizon J(R)=R(1−κR), hence κ ≤ 1/R. Also
[(f−1)/r²]′ = 2J/r⁴ ≥ 0, so f ≤ 1−r²/R² ≤ 1−κ²r².
This proves the inequality. Equality forces κR=1, hence J=0
throughout, f=1−r²/R² and Λ_eff=3κ². For a strict control take
R=1, f=(1−r²)(1−r²/4), giving T=5r²/4, κ=3/4.

Radial saturation matters. Keep that U²=f but set q²=f(1+40r²/81).
Now κ=11/12 and q²+κ²r²=1 at r=1/2 despite nonconstant curvature.
The radial null Ricci is 80f/(81+40r²). The angular one is
5(3840x³+5264x²−8359x+5184)/(4(81+40x)²), x=r²,
positive since the quadratic has negative discriminant.

## Two shells on the de Sitter branch

Given that branch independently, βᵣ²=π(A_H−Aᵣ). Write W=10×4²⁰²
and let F be the common proper area per unit face. Suppose the shells
have areas (W−1)F and (W−2)F. Put d=A_H/F−W > −1. Then

    (β_B/β_A)² = (2+d)/(1+d),     d = 1/((β_B/β_A)²−1)−1.

Thus √2 fixes A_H=WF without an absolute thermometer gain. For
F=2×1.6309682414 Planck areas and the one-pulse angular frequency
(5−√5)π/12 per Planck time, d=0 predicts up/down ratios **0.09863
and 0.03778**. These require the detector to couple thermally at that
gap. The equal-area conversion and identification of the two enormous
shells remain independent physical premises. The [loop measurement](../operational_endpoint/README.md)
cannot distinguish a patch from its complement.

## Test the proposed placement before thermometry

For a stationary comparison of the same propagating marks with constant
delays the received angular frequencies obey bᵢ=qᵢωᵢ. If the two local
hands have the same proper frequency then b_B/b_A = β_B/β_A. If gains
differ, the received ratio still predicts the ratio of log(down/up)
at those two gaps, but no longer the temperature ratio.

Use the [two unit faces](../action_area/FACES.md) and [frozen beacon counts](../beacon_observation/results.json).
The [mounted replay](mounted.json) reproduces the counts on release
20261203-electric-seams-v1, radius-3000 manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
In this retrospective test assign station A (1597151106) on rim 0 to
the complement of face 0, and B (1597151119) on rim 2 to the complement
of both faces. Rim membership is checked. Physical shell membership is
hypothetical. Observer 0 receives the same endpoint versions 10 and 62
for both, so its elapsed phase cancels. The source spans are 37.62578
and 37.62905 radians. Allow 0.01643 radian per span under the inherited
simultaneous 99% simulated-count bound and continuous unwrap.

The [replay](check.py) gives **0.99921–1.00097**, excluding √2.
Even granting the proposed geometry with unknown d and equal gains,
the unrounded upper endpoint requires d > 519. A synthetic d=1000
passes the ratio alone. These programmed hands count productive
commitments. This excludes their joint interpretation as the stated
proper clocks on these particular shells with stationary mark transfer.
It leaves other readings and the [physical area premise](../fixed_capacity/README.md)
open. Run from this directory with `python3 -B check.py`.

## Frozen data and current release

The original beacon instrument’s whole-receipt `--verify` fails on the
current release. Exactly one field changes, `archive.material_sha256.rows.u8`.
The frozen SHA-256 is
`94063356c603f8ada936597fc05a5af3f8cfc921a9e7220ada3c99a9752e4509`.
The current file and release manifest give
`ac7fd5a465c7db7dba96cd9bba65faa86b1dd4cee0568c6dfcdf692f71af6317`.
The byte change has no identified cause here.

The [mounted check](mounted.py) reruns the original instrument, hashing
the four input arrays and central journal. It requires those two specific
row digests and compares all remaining fields by canonical JSON hash.
Every reported booking, transfer identity, phase, click panel and timing
interval agrees. This establishes reproducibility of this comparison on
the current cut. Other uses of the material arrays need their own checks.
The [controls](test_mounted.py) reject a different row digest, a changed
key digest or a single altered click. Both original receipts stay frozen.

From the RER root run the first command for the frozen analysis alone.
The second also checks the mounted cut against [the comparison receipt](mounted.json).

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/thermal_scale
python3 -B "$d/check.py"
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.thermal_scale.mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000"
python3 -B -m pytest -q -p no:cacheprovider "$d/test_mounted.py"
~~~
