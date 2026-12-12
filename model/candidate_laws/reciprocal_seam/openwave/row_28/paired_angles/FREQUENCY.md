# The two signals can replace the radius survey

**Ten angular comparisons already have the relevant pair of clock readings.** Under the static spherical and focusing hypotheses the most generous of their angle predictions allows a reception interval of at most 0.826521 for one unit between emissions. The shortest lower clock bound is 0.997544. The two signals therefore test the geometry without assuming any area per cell or measuring distance across the screen. These are ten comparisons on seven pairs of stations, including repeats and reversals.

[Program](frequency.py) · [Readings](frequency.json) · [Tests](test_frequency.py) · [Lean bound](Frequency.lean) · [Angle theorem](README.md)

## Three observers and a single outward line

Keep the [oblique launch](README.md#the-observer-comparison) with directions α at A, β at B and opening φ at O. Require calibrated static stations on the same regular spherical domain, the same two null focusing signs, a direct ray with increasing radius and no winding, and acute angles with α > φ + β. The last inequality selects the positive-curvature case when the bound is sharp.

A sends two pulses to B. Measure ρ, the interval between receptions on B’s clock divided by the interval between launches on A’s. The units must agree, but the origins are immaterial. Stationarity and matched path and detector delays give ρ = q(b)/q(a). The conserved impact parameter gives

    m = sin β / sin α = u ρ,    u = a/b.

This determines u using the independently observed shift. No radial survey or comparison to O’s clock enters. The single sharp test is

    ρ ≤ m (cos β − cos φ cos α) / (cos φ cos β − cos α).

**Equality forces constant curvature inside B.** Set A₀ = cos α, P = cos φ, B₀ = cos β. The deficit condition implies B₀ > A₀ and P B₀ > A₀. For u ≥ P the bound is strict because (B₀−P A₀)P − (P B₀−A₀) = A₀(1−P²) > 0. For u < P, squaring the two positive bounds in the [oblique proof](README.md#proof) gives

    0 ≤ A₀²(1−P²)(1−u²) − (P−u)²(B₀²−A₀²)
      = [(B₀−P A₀)u − (P B₀−A₀)] [P B₀+A₀ − (B₀+P A₀)u].

The second bracket is strictly positive. Substituting m = uρ gives the bound. The [finite algebra](Frequency.lean) verifies this step and that equality forces saturation of the angular test. The integral argument in the oblique proof then fixes the interior, including

    q(a) = sin φ sin α / (cos β − cos φ cos α).

One timed prompt radial echo from A to O and back can set the scale. Let L be half the corrected duration on A times the calibrated light speed. For q(a) < 1, integrating the static light time gives

    Λeff = 3 [q(a) acosh(1/q(a)) / L]².

Equivalently, a calibrated shell at A with the same proper area as an electric patch of weight p gives the [screen value](../operational_endpoint/README.md) if q(a)² = J_loop/p. A fitted time unit would spoil the absolute test. This is an effective curvature on a ball. Identifying the vacuum contribution and any extension to a late horizon requires the corresponding physical premises.

## Why a clock at the far end matters

Even an entire optical survey, with every return timed on A, leaves a conformal freedom. Take the de Sitter metric in areal coordinate r with f = 1 − k r² > 0. Divide its line element squared by h(r)², where

    h(r) = 1 + ε(r²−a²),     0 < ε < 1/(a²+b²).

The new radius r/h increases all the way to B. Every direction, null path and A-clock light duration is unchanged, since h(a) = 1. Both focusing signs remain allowed. In the new orthonormal frame the radial and tangential null contractions are 4ε f h and 4ε h. To verify, substitute the new lapse h(0)√f/h and radial derivative √f (1−rh′/h) into the [metric identities](../vacuum_identity/README.md#boundary-identity). The new ρ is smaller by the factor 1/h(b), which the second clock can detect.

In the control with a = 1, b = 2, k = 1/9 and α = 1.1 radians, integration recovers k and saturates the bound. With ε = 1/10 the radius ratio moves from 1/2 to 13/20 and ρ drops to its original value divided by 1.3. The two models have the same m. This exhibits the ambiguity for optical readings timed only at A.

## What is available on the registered release

The [angle detector](../sky_angles/README.md) and [paired clock acquisition](../grazing/README.md#which-stations-agree-on-level-202) use the same 95-face aperture of release `20261203-electric-seams-v1`. The [receipt](frequency.json) binds both manifest digests and the clock file. This is a retrospective intersection. For each pair use the first enrolled edge of its ordered rim as the local material hand. The estimator re-reads the two quadratures and uses the reciprocal interval if the pulse was booked the other way, assuming stationary transfer. The ten combinations do not represent ten independent clock trials.

All 222 positive angular comparisons give ceilings below 0.987583 for the exact electric directions. Ten use a pair of clocks in the existing 13-pair acquisition. Their largest ceiling is below 0.826521. All ten fail the measured interval test, including the five with strictly positive first delays on every side. For instance the same clocks at faces 47 and 2 give [0.997568, 1.002149] in this direction. With centre 50 the maximum allowed ratio is below 0.826521, and with centre 89 it is below 0.414552. Face 2 includes observer 0. Each trial tests its own proposed centre.

The program bounds the trigonometric expressions using outward rational square roots. A separate root calculation checks every matched bound. The 99% simultaneous coverage applies to the supplied equal-exposure binary hands. The angle predictions use exact mean first changes. The equal-exposure operation, equal-gain direction meter, assumed ray and physical clock correspondence are the tested reading. This exclusion does not apply to another reconstructed receiver. Under finite observational error, merely overlapping the bound would not prove equality.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.paired_angles
python -m "$p.frequency"
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/paired_angles
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/paired_angles/Frequency.lean)
~~~
