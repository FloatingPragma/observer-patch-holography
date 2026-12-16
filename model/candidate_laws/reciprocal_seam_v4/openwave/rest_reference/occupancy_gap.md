# Predict a spatial gap from six local charge counts

**2a · All eight native forecasts agree with the independent [spatial intervals](spatial_gap.md).**
A change confined to the two-crossing price also passes all eight. Interchanging
weak and strong fields fails on both observables in every case.

[Reader](occupancy_gap.py) · [Counts, price intervals and forecasts](occupancy_gap.json) ·
[Forward checks](test_occupancy_gap.py)

## Records and calibration

Use the two [electrical paths](electric_gap.md), Level 202 r13952, release
`20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`, seed
2026120202, shot 0. The receipt pins the manifest and both input packets.
On fresh simulated copies, start with lowers at seats 0,1 and vacancies
at 2,3, fields (0,f,0) and a fixed balanced exterior. Middle and outer
contacts alternate. Holder 1370751981 or 1370965884 asks only whether
seat 2 holds a lower, once per copy at a chosen continuing local write
after release. No programmed holds or intermediate measurements.

Take as calibration the supplied six-count inversion on placements
01, 02, 03, 12, 13, 23 with relative diagonal prices
`0, a, a+b, a+b, a+2b, c`, symmetric outer links and exchange g=π/4.
The search covered |a|≤.2, 0≤b≤.2, |c|≤1. The numerical price boxes
are inputs, without a claim of directed rounding or independent replay
of the inverse. We check all 192 frequencies, including the reserved
writes 7–12, by direct forward evolution. With 2⁴⁴ virtual copies per
question the simultaneous 99% Hoeffding allowance is 5.478·10⁻⁷.
This omits systematic errors. The comparison uses no odd-sign reading.

## A prediction across preparations

The first occupancy gives transfer p. On the shared exchange calibration
the signed detuning is r=a/(2g). The short positive branch of the alternating
one-lower guide then predicts

    κ = 2 asinh |r|,       δ = 2 asin(√p |r|).

Here κ is per two-seat cell and δ per two continuing writes. Each path
and field is treated separately. The native interval widths are below
4.52·10⁻⁶ and 3.28·10⁻⁶ respectively, over 13 times narrower than in
the one-contact forecast, with 256 times as many copies per question
and a stronger calibration. The spatial intervals are narrower still
on the strong fields. No shared absolute clock is used.

For X=sinh²(κ/2)=A+Br+λr², the [opposite-sign bound](electric_gap.py)
gives √(A/X₋₁) below **1.85%** for λ=1 or **2.13%** for free λ
on both native paths when A≥0, retaining the spatial probability allowances. Indeed the
secant at zero between u<0<v gives A−λuv between the two X readings.
Use the weak pair alone for λ=1 and eliminate λ with the strong pair
otherwise. This constrains only the additional normalized intercept. Zero detuning
would correspond to f=−3/2, outside the integer field menu. This is an
extrapolation within the quadratic model. A term proportional to the
product of (r−rᵢ) over the four sampled detunings could change the
intercept without changing any of these readings. The [reversed field
comparison](mirror_step.md) separately checks a spatial step.
The control c→c−f/18 preserves a and p. A common price per lower also
drops out. Neither the double response nor an absolute rest energy
follows from these gap readings.

Replay with `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.occupancy_gap`
from the repository root. Optional `--packet DIR` re-extracts the pinned
`records.json` and `results.json` from the charge-only study.
