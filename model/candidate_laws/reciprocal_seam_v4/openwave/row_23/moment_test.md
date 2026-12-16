# Can the guide resolve the electron anomaly?

**2a · The supplied spin-sensitive guide gives 2.** The simulated counts
allow both 2 and the [2022 CODATA](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
electron magnitude |gₑ| = 2.00231930436092(36). The comparison uses no mass
conversion. Identifying the two dimensionless readings would predict a
zero anomaly on this guide, whereas the electron has (|gₑ|−2)/2 =
0.00115965218046(18).

[Replay](moment_test.py) · [Counts](moment_test.json) · [Checks](test_moment_test.py)

## What the collector reads

Use the [64 patches and matched contact clocks](../../research/internal_charge/README.md)
of the supplied guide. The collector at (0,0,0) first fits speed v from
two **unexposed** moving launches and recovers the alternating phase
a = π/8 in a separate path survey. Hold both fixed. On fresh exposed
replicas the collector records the inlet fractions pₛ(1), pₛ(2) for
spin labels s = −1,+1. The [four held probabilities](../../research/internal_charge/READINGS.md#withhold-the-spin-response)
come from propagating the full guide. Use the stated frequency branch
0 < Wₛ < π/2. Then cos² Wₛ = pₛ(2)/(4pₛ(1)). The dispersion gives

    Wₛ² = d² + v²[(2−cos a)² + (1−s sin a)²],
    Q = (W₋²−W₊²)/(2v² sin a) = 2.

The common offset d cancels. With the same phase but no spin dependence
in the bookings, |Q| < 10⁻⁸. The CODATA value enters only after recovery.

## Fixed-calibration power check

The [seeded example](../../research/internal_charge/loop.py) uses two
million independent trials per setting. Its simultaneous 99% interval
is [1.9880177, 2.0093970] rounded outwards. For N per setting, take
e = √(ln(800)/(2N)) + 10⁻¹⁰ by the four-rate Hoeffding bound and numerical
allowance. Propagate each rate interval through the inverse above, including
the unexposed speed interval. On ideal-centred frequencies the upper bound
passes below |gₑ| between 42.54 and 42.55 million per setting.

For a power guarantee, with probability at least .99 the four sampled
frequencies are within e of their guide values. Their radius-e box then
lies inside the radius-2e box about those values. This larger box clears
the target even one quoted standard uncertainty lower at 170.18 million
per setting. At 170.17 million this sufficient bound still overlaps.
These are calculated design bounds under the guide prediction. They
exclude sampling error in the speed and phase surveys and any clock drift.

**Scope.** A staggered finite exposure on booked paths has no established
identification here with twice the electron's spin-to-cyclotron frequency
ratio in a uniform weak field. That physical identification would be an extra
hypothesis even with unlimited trials. The [guide changes the release](../../research/internal_charge/README.md#which-parts-come-from-the-registered-release).
There is no OW-23 inference of a coupling change across independently
calibrated scales or its onset from a lightest charged excitation.

Regenerate from the repository root with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.moment_test`.
