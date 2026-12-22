# Which replies reach home 0, and what do the clocks read?

**2a · Received comparisons.** On both tested allocations home 0 identifies
all five replies. In ten additional settlements it identifies exactly
the prefix the relay transmits. The first two complete round trips
predict all later return counts exactly. Their duration in free spin
units changes appreciably in the rolling preparations. The pooled
de Sitter prediction follows those changes better than constant or
affine timing. The ordering can reverse at an individual home.

**2b · Scope.** The same six-write travel rule combined with the
[measured probe mass](PROBE.md) fits the pooled rolling clocks more
closely still. A static optical geometry with changing instruments
gives those readings too. The results establish a comparison of
clocks and detected pulses in a selected preparation. They leave
proper calibration and spatial curvature open.

[Reader](trips.py) · [Results and control traces](trips.json) ·
[Tests](test_trips.py) · [Release and follow-up choices](PLAN.md)

## Identifying the replies

The [receiver](receive.py) opens the sealed deliveries at homes 0 and
15, checks their agreement, then reconstructs the committed rates and
laboratory outcomes. Home 0 emits a differential impulse ±16384 at
corners 166 and 163. Home 15 takes the difference at 415 and 408. At
a trigger it schedules a reply ±1048576 on that pair in the next
opening. Home 0 reads its own rate difference. Both
[listeners](../unison/round_screen/series.py) subtract the tails
predicted from their earlier detections using the existing
[Arc pilot](../unison/round_screen/radar.json). The absolute residual
thresholds are 256 at home 15 and 49152 at home 0. The readings are
available from the closing reports. The home decoder can be replayed
causally. The actual relay actuator uses the local listener.

A launch at count s is recorded in the opening after s completed
writes. A threshold at count t uses the closing of write t. The
following triples use the matched commit labels of these two homes.
The send and reply launches are checked against the impulse records.
No clock profile enters the detectors.

| Preparation | Send, relay trigger and return, in order | Working clock |
| --- | --- | --- |
| Rise, vacuum and other short stimulated runs | (9,12,15), (13,16,19), (17,20,23), (21,24,27), (25,28,31) | 1–37 except turn 1–23 and outward 1–20 |
| Late and horizon | (173,176,179), (177,180,183), (181,184,187), (185,188,191), (189,192,195) | 159–195 |
| Early | Same five long trips | 97–133 |
| Quiet | No launches or hits | 1–37 |

For each of rise and late repeat the entire allocation and measurement
with exactly the first k reply actuations enabled, k = 0 through 4.
For every repeat the allocation and laboratory hashes match their
active counterpart. The control traces, two receipts and hashes are in
`truncated` in the results. At home 0 the five repeats yield precisely
the first 0, 1, 2, 3 and 4 hits. With no replies the largest absolute
residual at home 0 is below 35449 in each allocation. These are
additional simulations with matched streams, separate from the
original histories.

**Detector failure.** The subtraction template at home 15 expects
its own strong reply. With every reply disabled, it registers 26 hits
on the short record and 20 on the long one. Its later hits cannot
identify new independent arrivals in that control. This is why the
test also checks actual outgoing impulses and home 0's detections.
A threshold delay can include processing and pulse shape. It is
unsafe to identify it with a physical null transit without another
calibration. See the [crest comparison](../unison/round_screen/CRESTS.md).

## Three clock estimates

At each active write compute X and Y from the two free-spin success
fractions as twice the fraction minus one. Use the home 0 counts
alone, home 15 alone, or the totals over all 1280 homes. The latter
requires matching local versions, the same preparation and a common
gap. Each setting has 256 trials per home per write. Set T = 0 at
release and accumulate atan2(Y,X)/5. The coefficient 5 is supplied
by the [transition law](candidate.py). Only the positive half-turn
branch is used. The cap and calibration imply a true turn below
5 × 8 × 0.061472 < π. All measured directions are in that branch.
This reconstructs a clock by adding readings on fresh spins. It
does not track a single spin throughout a trip.

For one reader over J services with n trials per axis, conditional on
the reference and independent sampling, all 2J means have absolute
error at most ε = √(2 log(4J/0.05)/n) with probability at least 95%
by Hoeffding and a union bound. Use arcsin(√2 ε/√(X²+Y²))/5 per
increment from the disk enclosing the true vector. Sum only over
the interval being timed. The six-write pooled half widths are below
0.012 on rise, late, vacuum and horizon. The individual-home bounds
can exceed 0.43. This is a simultaneous bound per reader and run.
It excludes a common duration when the intervals have empty
intersection. It supplies no confidence interval for the nonlinear
two-trip predictor. The fits below are descriptive and the trips
share some of the same increments.

## From the first two returns to the next three

Use only complete clock intervals. Denote the cumulative readings at
send and return by x and z. Fit all timing rules to the first two
trips or take their stated calibrations. Condition each prediction
on the observed later send. The third send precedes the second
return, so a fit becomes available during that trip. All scores
are retrospective. No claim of a filed advance forecast follows.

**Zero-energy model.** The [rolling equation](ROLL.md) on its
zero-energy branch gives χ⁻² = sin η after an optical origin shift.
In the proposed comoving geometry dT = χ² dη, hence
exp T = C tan(η/2), C positive. If both legs are prompt null flights
over the same fixed angular gap D, the round trip adds 2D to η.
The tangent addition formula gives

    exp z = (exp x + A)/(1 − B exp x),
    A = C tan D,   B = tan D / C.

Writing u = exp x and v = exp z, each pair fixes v−u = A+Buv.
The first two yield A and B, with neither a distance nor an optical
origin fitted later. Positive A and B and a positive denominator
are required. The relay prediction replaces both coefficients by
their values divided by 1+√(1+AB), corresponding to half the path.
For the home 0 fit the intermediate comparison uses the actual home
15 clock with the same release mark. For a single other reader all
three labels use that reader's reconstruction.

The control with constant duration adds the mean of the first two
delays. The affine rule draws a line through the first two (x,z)
pairs. A unit-rate control adds six calibrated optical steps δ.
The count rule takes the common lag in the first two trips and
predicts the later **counts** with zero error. A separate conversion
adds δ times the sum of the six corresponding positive probe
masses to x. This last comparison needs independent position
reports over the held interval. Its extra observations make it a
test of a common response, outside the two-training-pair forecast.

## Held return errors

Root mean square error in T for pooled counts. The last column uses
the additional probe measurements. There are three held returns
except on turn, with one. Outward gives only the training pair.
Early has no complete timed trip and quiet has no trips.

| Preparation | de Sitter | Constant duration | Affine | Probe with count lag |
| --- | ---: | ---: | ---: | ---: |
| Rise | 0.00725 | 0.12318 | 0.13047 | 0.00076 |
| Late | 0.01149 | 0.48185 | 0.37284 | 0.00121 |
| Vacuum | 0.00192 | 0.09984 | 0.11410 | 0.00054 |
| Horizon | 0.00975 | 0.37770 | 0.28308 | 0.00060 |
| Positive | 0.01199 | 0.01696 | 0.05381 | 0.00125 |
| Negative | 0.00970 | 0.10291 | 0.14261 | 0.00011 |
| Turn | 0.00296 | 0.63381 | 0.30531 | 0.00039 |
| Equilibrium | 0.01811 | 0.00133 | 0.00036 | 0.00109 |
| Frozen | 0.11646 | 0.00046 | 0.00532 | 0.00047 |
| Detuned bias | 0.00066 | 0.12351 | 0.12515 | 0.00009 |

For rise the five pooled delays are 0.376, 0.373, 0.396, 0.453 and
0.571. For late they are 0.383, 0.419, 0.502, 0.677 and 1.182.
The same launch count lag covers later clock ages in late. The
pooled intervals exclude constant duration for these two runs,
vacuum and horizon. The stationary controls retain constant duration.

| Reader | de Sitter | Constant duration | Affine | Probe with count lag |
| --- | ---: | ---: | ---: | ---: |
| Rise 0 | 0.11435 | 0.07945 | 0.06767 | 0.03860 |
| Rise 15 | 0.06074 | 0.10818 | 0.09860 | 0.04100 |
| Late 0 | 0.10403 | 0.49480 | 0.41160 | 0.01602 |
| Late 15 | 0.62651 | 0.44555 | 0.21383 | 0.02881 |

The home 0 model predicts the actual home 15 relay marks to RMS
0.213 on rise and 0.0405 on late. The corresponding pooled
midpoint errors are 0.00243 and 0.00324. The inferred pooled angles
are 0.18452 and 0.18601 radians, close to three optical writes.
These fitted effective angles include detector delay. Near a small
denominator a modest clock error can move the prediction sharply.

Vacuum and horizon select zero energy in their preparation. Rise and
late are already displaced from that solution. Both fit the pooled
geometric rule substantially better than constant time, so this
ranking cannot identify exact zero energy. The same optical field
data recur across controls, and late uses knowledge of the allocation
duration. The records permit a changing clock on a static cylinder.
Testing a common proper standard still requires the
[independent motion or mass comparison](MATTER.md).

Run `python3 -B -m model.candidate_laws.unison_rise.trips` from the
repository root to replay the detections, controls and scores. Use
`--write` to replace the saved comparison. The [tests](test_trips.py)
also check the angular formula on unequally spaced launches.
