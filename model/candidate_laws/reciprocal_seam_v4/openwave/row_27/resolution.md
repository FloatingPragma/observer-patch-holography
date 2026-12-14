# Do the histories establish zero gravity?

**No. A flat exterior and a family of exteriors with genuine tidal curvature reproduce exactly the same order on all 86,526 receiver entries.** This remains true with one proper unit per entry at all seven receivers in this test. A stronger comparison changes the order. The records alone do not say which, if any, of these geometries the observers occupy.

[Exact margins](resolution.py) · [Receipt](resolution.json) · [Independent geometry checks](test_resolution.py) · [Clock test](threshold_clock.md) · [Volume comparison](../row_26/volume_mass.md)

## Same events on seven clocks

Use the [seven records](../slice202/ranges.md) on the Level 202 radius 13,952 primary, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Compare all entries of observer 0 (C), its three suppliers, B and its two neighbours. For each ordered station pair the index threshold D distinguishes dependency from absence of dependency. Test whether these particular comparisons could be exact causal accessibility for stationary clocks. The histories measure neither an exterior mass nor a stationary source. No field measurement enters.

For the control supply equal proper clock units and choose aligned epochs. C is at the origin. Place its three suppliers at x = .65, equally spaced on a transverse circle of radius .637. Put B at x = L = 3727.35 and its two neighbours at L−.87 and L+.87 respectively, all on the axis. These are **supplied positions**. For every distinct ordered pair the Euclidean distance s satisfies

    D−1 + .08 < s < D−.08.

The program checks squared distances as rationals. Thus flat spacetime gives the entire receiver order with margin.

## How much can be hidden?

Place the centre at x = −L and consider a Schwarzschild exterior in isotropic coordinates at radius ρ from that centre. Use c = 1, mass length m and u = m/(2ρ). The static lapse referred to infinity is A = (1−u)/(1+u), spatial lengths are multiplied by (1+u)² and optical lengths by (1+u)³/(1−u). This follows from substituting areal radius r = ρ(1+u)² in f = 1−2m/r. Use the exterior causal geometry with no faster route through an interior.

For **every 0 ≤ m ≤ .01**, each clock reading j occurs at comparison time j/A. Its offset from j is between zero and .037432 because j ≤ 13952 and ρ ≥ L. The offset difference therefore costs at most .037432. A shortest optical path is at least s. The straight chord stays at ρ ≥ L and costs at most s + .020009. The combined change is below .08. Every ordered pair on opposite sides of the arrival threshold remains there. Same-station order is preserved too.

At m = .01, a released observer initially accelerates inward relative to the supporting station at C by m/(r²√f) ≈ 7.198 × 10⁻¹⁰ per central tick length. B's clock rate relative to C is 1.00000134144. Over B's 10,224 comparable intervals that shifts the elapsed central time by **.013715 of one tick**. This is an example of an unresolved signal, not a measured acceleration or an estimate of the size predicted by v4. L and 2L are isotropic radii. Their areal radii have a slightly different ratio.

Keep the positions and increase m to 1. The elapsed shift is now 1.37139 ticks. The [timing inequality](threshold_clock.md#the-long-interval) permits less than one, even changing the epoch. Thus the instrument can reject a sufficiently large change in this family. The .01 choice is a sufficient example, not the largest allowed mass.

## The comparison that would separate them

If B emitted two identifiable pulses 10,224 local intervals apart along the same static path, C could compare the arrival interval to a calibrated local phase. The unknown travel time cancels. The flat and .01 predictions would separate with a total interval uncertainty below .00685 ticks per prediction, including gain, pulse identification and any change of delay. The journal dependencies are not two such pulses. The [two-volume test](../row_26/volume_mass.md) gives an independent route on a surveyed exterior.

This example matches only the **order restricted to the seven receivers**. The [other home events](../row_28/optical_patch.md) impose additional requirements. It is neither a fit of all records nor evidence that a particular defect gravitates. Attributing a signal to one source still requires a matched change in its preparation and the finite source-to-geometry implication.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.resolution"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_resolution"
~~~
