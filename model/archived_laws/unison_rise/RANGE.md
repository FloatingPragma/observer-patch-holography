# Range before the first differential trip

**2a and 2b · Reach.** Homes 0 and 15 see the first large pulse peak
three whole commits apart. All ten later threshold legs also take three
commits. The agreement depends on the marker. With sub-commit peak
interpolation the first estimate is **3.776 commits**, corresponding to
**0.23207 rad**. The registered leg takes **0.18439 rad** with the same
optical calibration. These are two operational estimates of the link.

[Reader](range_calibration.py) · [Receipts, 641 markers and bearings](range_calibration.json)
· [Tests](test_range_calibration.py) · [Reach records](records/reach/)

## Two clocks and the aperture of a measurement

Use only the received faces and first 173 active rate bundles for the range
estimate. The pulse at corner 0 is in opening 97. The first differential
send is after write 173. Each corner's holders can date a marker on their
local sequence, using the agreement on pass labels to compare records.
This is a replay after delivery. A marker dated locally before the send
might reach another home later.

Following [Arc's rule](../unison/round_screen/TRANSIT.md), date the first
positive rate maximum at least 512. Require a rise and then a nonincrease.
For samples a,b,c about maximum j counted from launch, the interpolated
age is j−1/2 + (c−a)/[2(2b−a−c)]. The half step places the rate at
mid-commit. The following write confirms the peak. The two station
detectors average their own dipole corners before locating a peak.

| Home | Corners | Peak write from launch | Offset | Interpolated age |
|---|---|---:|---:|---:|
| 0 | 166, 163 | 3 | −0.432626 | 2.067374 |
| 15 | 415, 408 | 6 | +0.343244 | 5.843244 |

Taking the difference as a one-way travel time assumes that the two
dipole midpoints lie on the same outward ray from corner 0, with common
marker speed and no differential processing delay. The supplied [round
chart](../unison/round_screen/SURFACE.md) gives 0.232949 rad between the
midpoints. The [earlier estimator](../unison/round_screen/NEIGHBOURS.md)
multiplies the difference by π/51 and gives 0.232593 rad. Here the
[first 32 pulse commits](OPTICAL.md) give δ = 0.06146217 rad per commit.
The measured difference times δ gives 0.232073 rad. Varying δ alone over
its 99.5% interval gives 0.231969–0.232177 rad. Even the chart value lies
outside this narrow band. It omits all uncertainty in marker timing,
aperture, directional alignment and conversion to a travel distance.

After fixing that estimate, read the [send, reply and return marks](trips.py)
on all 195 writes. The first triple is (173,176,179) and the next four
advance by four each. The observed leg differs from the interpolated
prediction by 0.775870 count or 0.047687 rad. Allow either marker anywhere
within half a count of its sampled midpoint. The difference can then span
2 to 4 counts, or 0.12287 to 0.24596 rad including optical step uncertainty.
This is a timing convention sensitivity, with no confidence level for
physical travel. The stronger differential launch in the separate
[crest experiment](../unison/round_screen/CRESTS.md) yielded 3.98427
counts averaged over both legs at home 15 after matched subtraction.
That test required an extra disabled preparation.

| Relay home | Pre-trip radial difference | Historical differential crest average |
|---:|---:|---:|
| 15 | 3.776 | 3.984 |
| 62 | 8.251 | 7.894 |
| 52 | 12.893 | 12.072 |
| 432 | 17.266 | 16.223 |
| 445 | 22.008 | 20.694 |

For the four other placements the radial estimates miss by 0.951 count
RMS. A fixed latency taken from the historical home 15 crest misses by
11.288. Only home 15 answers in Reach. The remaining radial estimates are
from its first pulse. The other column comes from the archived experiments
on the same 4804 allocation.

## Which way did the signal come from?

All 641 non-source first rate markers are confirmed locally by write 148.
Thresholds 256 and 1,024 give the same peak indices as 512. Corner 3,
the antipode in the round chart, peaks on write 51 from launch with
interpolated age 50.622. Give the source the known launch age zero.

At each corner list its d neighbours in oriented triangle order starting
at the smallest address. Assign equal sectors. With neighbouring crest ages
tⱼ, take the argument of

    −(2/d) Σⱼ (tⱼ − mean t) exp(2π i j/d).

If ages vary as a constant minus A cos(2πj/d − β), this gives β exactly.
It estimates the direction of earlier arrivals in the local fan. Compare
against the chart tangent towards the source, using the same first ray
and orientation. Exclude source and antipode where that tangent is undefined.
Across the 640 remaining sites RMS error is 1.134° (near 1.213°, far
1.037°), worst 3.197°. Substituting shortest edge counts for measured ages
gives 8.623° RMS. Misaligning the records by one neighbour gives 60.216°.
The inferred direction uses local ordering and exchanged arrival records.
The reference tangent uses supplied directions.

A single radial illumination leaves an azimuth ambiguity. Rotate the home
15 corner pair about the source by the [fivefold incidence permutation](../unison/round_screen/ANGULAR.md)
while keeping home 0 fixed. All five pairs' measured ages span less than
0.001 count. The assigned midpoint distances from home 0 span 0.233 to
0.412 rad. The labelled correspondences matter when selecting the outward
ray. Arrival ages alone cannot identify arbitrary bearings between pairs.

## Growth of the region reached

Fit a proportional lag against chart angle on the 163 non-source even
addresses through the equator. On 143 odd addresses strictly beyond it,
excluding the antipode, this gives 0.237 commit RMS error. The separately
fitted chord model gives 6.188. Applying δ directly as the angular speed
of the crests gives 0.978. None of 9,259 held pairs separated in radial
angle by over 0.05 rad reverses arrival order.

Also count the fraction f of all corner addresses whose interpolated
marker age has elapsed. At ages 8, 16, 24, 32, 40 and 48 the fractions
are .056, .212, .407, .656, .874 and .975. For a constant-speed cap on a
unit sphere the corresponding fraction is [1−cos(min(π,vt))]/2. Fit v
through zero to acos(1−2f) on ages 4–24. Fit the fractional linear and
flat-disk laws to f itself with one scale each and cap both at one.

| Weight | Cap fit, rad per count | Cap RMS | Cap using δ | Linear RMS | Flat disk RMS |
|---|---:|---:|---:|---:|---:|
| Equal address | .05932 | .01086 | .02319 | .24953 | .11215 |
| Supplied area | .05913 | .01226 | .02267 | .25304 | .11054 |

Errors are absolute fractions on ages 25–51. These are correlated cumulative
readings and development splits on a known comparison. They measure the
growth of signal coverage on the enrolled screen. They leave changes in
body separations, horizon radius and proper-time calibration open.

Run `python -m model.candidate_laws.unison_rise.range_calibration` from
the repository root for the numerical replay.
