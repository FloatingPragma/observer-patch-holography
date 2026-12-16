# Can the three pilot readings cover the intervals?

**2a → 2b · A nonzero reading on a dense set suffices.** Three positive
samples alone still admit an open interval in which every launch is
silent. Two additional conditions below would each exclude such a gap.
Neither condition follows from the three samples.

[Pulse comparison](q_strip.md) · [Four-word readings](q_strip.json) ·
[Checks](test_q_strip_cover.py) · [Finite implication](QStrip.lean)

## What the contacts fix

Use the [Q release](q_release.md) on the DE background, Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
On each sharp outcome use separate pulse signs after the first field
record and compare half the signed difference at the second. Add
1597170000 to the addresses. At 7413→7458, 7414→7415 and 7765→7786
the uniform pilot gives (1,1,1). The equal-flux control gives (1,½,1).

These are also the values of u = 6 ΔΦ/(κ a) at launch in the calibrated
[field action](../row_27/q_reciprocal.md). The chart weights a are
(1,2,1) on Q, M and BK. The kick changes momentum and leaves electric
differences unchanged. The scalar drift per record is ΔΦ/(3a), equal
to u at κ = 18. The three responses to Q alone, AB alone and the
uniform drive have determinant of magnitude two. They span the three
sampled values.

## Two sufficient tests

Assume a common spacelike launch cut, with a pure momentum kick
throughout the two joining segments. Identify the u samples with
nodal momentum densities in a fixed chart, up to positive conversion.
This identification needs support information if the readings are
only face integrals. With zero spatial gradient of the pilot, nonzero
momentum implies a timelike gradient for any regular positive kinetic
coefficient. No interpolation of elapsed time is used.

Require independent conservation of the minimally coupled scalar stress
on the same geometry and normalization Z for blank and both signs.
The mean of the two stresses minus the blank then isolates the pilot
stress. Its divergence gives u² dZ = 0 up to a nonzero factor at launch.
Along a segment with Z continuously differentiable, dZ vanishes everywhere
if u is nonzero on a dense set. Apply this on Q–M and M–BK.

* **One interior break.** If u is continuous and real analytic on the
  open pieces of each segment with at most one internal breakpoint,
  every piece touches a positive endpoint. No piece vanishes identically.
  By analytic uniqueness the nonzero set is dense. This includes two
  polynomial pieces of arbitrary degree.
* **Variation test.** Let the two endpoint values be at least a,b > 0.
  A single zero would cost at least a+b in total variation, by inserting
  its position in the partition. Thus variation strictly below **2** for
  the uniform reading or **3/2** for the control suffices in these units.
  Subtract both endpoint error allowances from the corresponding threshold.
  The test uses no segment length. Additional samples can falsify an
  upper bound by their successive absolute differences. Certification
  needs an independent bound between samples.

## Sharpness at launch

Allow two interior breaks. Taper a to zero on the first third, hold zero
on the middle third, and rise to b on the last third. Use the increasing
ramp 10t³−15t⁴+6t⁵ on each rescaled third. This C² profile has variation
exactly a+b. Change Z between any two positive values only in the middle
third. Then u² dZ vanishes despite unequal endpoint normalizations.
The taper is linear in the input endpoint samples, so the same missing
interval can affect every pilot, including all their linear combinations.
An infinitely smooth example uses the normalized integral of
exp[−1/(t(1−t))] on 0<t<1 as the ramp.

This control preserves nodal launch data. It makes no claim to reproduce
later continuum evolution. The [area comparison](../row_27/q_reciprocal.md)
still needs the stress, geometry and sampling premises for its own interval.
