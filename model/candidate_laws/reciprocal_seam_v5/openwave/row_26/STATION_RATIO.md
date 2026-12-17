# Can the spatial comparison reject a miscalibrated entropy reading?

**2a · Yes, on the two prepared routes.** Divide a change caused by moving
the active fraction between routes by the total change when loading
both. The calibrated entropy comparison gives .18221. A separate
experiment counting visits at radial settings gives an interval
[.16563, .19905]. An alternative receiver that passes the first
aperture and the line test gives .14600, with a full interval below
the radial result. The comparison cancels any constant multiplier
common to the spatial responses.

**2b · Limits.** The spatial experiment uses a chosen relay and an angular
ruler. The named observers and tape settings matter. The radial settings
are successive questions on supplied copies. Their meaning as physical
shells is a premise. Even reversing **all** the spatial responses leaves
this ratio unchanged. It establishes neither the sign of gravity nor its
absolute strength.

[Entropy and total](ENCLOSING.md) · [Station input](station_input.json) ·
[Calculation](station_ratio.py) · [Result](station_ratio.json) ·
[Tests](test_station_ratio.py) · [Physical clock test](../row_27/relay_lapse.md)

## Two records with the same source settings

At fork 204 on v5 Level 202, job `20261216-v5-r13952-02` shot zero,
use the **original 54-visit words** and the two complementary exposures.
Both banks use the same centre and plus diagonal preparations with
equal frequencies and shifts $t=\pm1/16$. The two banks use
independently prepared copies. These are simulated follow-ups on the
[registered homes](../../research/holography/common/settled/scatter/README.md).
Neither the repeated releases nor the station comparisons were
present in the archived slice.

The station bank uses marked turns between A (1600534730) and
C (1600534731). Pairs of answers give a forward comparison, a
backward comparison or a wait. The relay requires survival between
the two ends for a chosen number of extra comparisons and advances
only the first step. Repeated visits count. Each setting uses a
separate estimate of its clock gate from the first disagreement
or the first tie of two fair tallies. Compare admission with a
balanced reference and use the change with strength at the origin.
The station reference and the setting-dependent gate correction
are part of the apparatus.

The [stored columns](station_input.json) identify the manifest and
extract by SHA-256. They retain the corrected depth $H$, its
half-width, and the nominal station coordinate $F$ from
`research/holography/common/settled/survival/relay.json` under this law,
SHA-256 `4616eea2c4d544985a37e23d84467b70c6154eeb2900e92d24b2fe841d666827`.
The analysis uses those columns at 24 intervals and the reported
error allowances of that experiment. The tests check the projection
against that revision when available. Angular settings use
$r_i=\sin(i\pi/48)$, $N_i=\cos(i\pi/48)$ and $F_i=-2\cot(i\pi/24)$.
A common additive change to every $H$ is immaterial.

## The test

Write $m_{ij}=(H_i-H_j)/(F_j-F_i)$. These are normalized differences
of station reports. A radial interpretation uses the
[spherical comparison](../../research/holography/common/settled/scatter/CUTS.md).
In the angular metric let the small admission change be
$q=q_0(1+2\epsilon h)$, with $h=NH$. The measured areal coordinate
then changes by $\epsilon r h$ at first order. Transforming the
radial coefficient to fixed areal radius gives
$m=-r^2(rh+N^2h')=-r^2N^3H'=-dH/dF$.
Thus each secant is an average in $F$. To use it over an entire
interval take the two localized changes to be at the centre and
$r_1=1/\sqrt2$. Take a one-sign central change supported between
0 and $\sin(\pi/48)$ so its mean weight lies within those extremes.
Assume no other changes in the intervening regions. This last
condition is stronger than measuring the two secants.

For the transfer use the inner slope $I=m_{4,8}$ and outer slope
$O=m_{14,18}$. For the load use $L=m_{14,18}$. With
$g(r)=(1-N(3/4)/N(r))/(3/4)$ compare
$$
 \frac{C_{3/4}^{\rm transfer}}{P^{\rm load}}
 \quad\hbox{with}\quad
 \frac{[g(r_0)-g(r_1)]I+g(r_1)O}{L}.
$$
The first side uses only the public answer proportions and the
aperture calibration. The second uses only station records and the
stated weights. The two changes have geometric increments $I,O-I$
on the two locations in the transfer. A common nonzero spatial
gain including a common grid factor cancels. No separate gains for
transfer and loading are permitted.

An [independent bound](station_bound.md) needs only monotone enclosed
response on the sampled annulus, with the specified gain. It does
not need a choice of profile inside the central bin.

## Results and controls

| Comparison | Result | Simultaneous interval |
|---|---:|---:|
| Transfer, inner station slope | .49798 | [.46890, .52706] |
| Transfer, outer station slope | −.00001 | [−.02084, .02082] |
| Load, outer station slope | .99712 | [.97629, 1.01795] |
| Station ratio | — | [.16563, .19905] |
| Clock receiver, entropy | .18221 | [.16421, .20144] |
| Offset receiver, entropy | .14600 | [.13244, .16029] |
| Clock receiver, active slope | .18223 | [.17342, .19131] |
| Offset receiver, active slope | .14600 | [.13937, .15280] |

Propagate the three gradient intervals and the two core extremes
through all corners. The denominator is strictly positive and the
ratio is separately monotone in each argument with the others fixed.
The [public errors](ENCLOSING.md) and station errors combine by a
union bound below $3.4\times10^{-8}$ on these instruments. This is a
retrospective comparison, with no allowance for the physical
interpretation of the instruments.

The fixed-clock and reflecting controls predict ratios above .2636
and below .1158 respectively. Both fail. Normalizing the station
reports by opportunity count changes both responses by one common
factor and passes. A complete sign reversal passes too. Retain the
individual station readings and the physical [time and bearing
comparison](../row_27/exterior_clocks.md) before inferring attraction.

To reproduce from RER use
```sh
m=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -W error -m "$m.station_ratio"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_station_ratio"
```
