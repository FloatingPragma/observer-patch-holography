# Can a private hand and the pulse agree on an antipodal trip?

**2a and 2b · Unison Arc.** Home 0 and the last home can limit the
optical range of every station by comparing two readings on the
same settlement. One reading is a pattern of private hand signs.
The other is the arrival of a recorded pulse. This test needs no
pin gain, corner areas, spatial coordinates or fitted dispersion.
Arc is the reference law. The final law remains open.

## A test with the distance withheld

Use the positive launch at the first corner of home 0 in the first
opening of each of the 20 [pulse histories](../README.md). The launch
and detector settings are supplied. Assign each other corner to its
lowest numbered reporting home. Both receivers compare the active
records after settlement, with one copy per origin. As in the
[transit comparison](../../TRANSIT.md), take the first positive rate
crest at or above 512, strictly above its predecessor and at least as
high as its successor. Also keep rate thresholds 256 and 1024 and the
first closing pin crest at or above 64. Use each series separately.

At a station with a crest at write $j$, the station can confirm it at
$j+1$. If every station succeeds, let $J$ be the **latest** such
confirmation. Any choice of an opposite station must use at most $J$
whole optical steps for this marker. This deliberately allows the
entire launch write and the extra confirmation write. There is no
sub-write interpolation. An absent marker leaves this test open.

The proposed common optical description has positive step $\delta$
over the first $10n+1$ writes, $n=2^L$. This includes the launch.
The matched writes order records. Constancy of the optical step is
a calibration hypothesis. On the first $10n$ gaps following write
one apply the [free-width hand test](INTERVAL.md). Allow any interval
of optical width less than $2\pi$, any placement and any positive
common gain constant in interval time. Retain the separate unaliased
even and odd branches and the assumptions on fresh signs and resets.
For each axis the test gives a necessary upper limit $\delta_+$.
Use it only if the entire window exists and $J\le 10n+1$.

If a station measures a first null trip of optical length $\chi$ by
this marker, it must satisfy

$$
 \chi\le J\delta\le J\delta_+.
$$

On a round optical screen that includes a station antipodal to the
launch, a first light trip there requires $\chi=\pi$. Thus an upper
range below $\pi$ rules out the joint identification for **any**
assignment of that station. The argument does not infer a round
screen from the wiring. It tests a prediction of that proposed
description. It allows arbitrary reassignment of the other stations.
The clock placement can change between runs.

The [reader](flight.py) uses six tail limits per axis and settlement
at risk 0.0001 each. Across twenty histories and both axes this
gives at least 97.6% simultaneous coverage for the fixed comparison
under the sign and clock assumptions. One upper step bounds the
recorded arrival at every station and threshold on that axis, so
the marker comparisons require no extra sign tests. The markers
define events on these particular records. The bounds give no
population estimate for the location of a noiseless crest. This
is an exploratory study of public records.

## What the two receivers find

In all four level 4 histories **every** one of the 2,561 receiving
stations has confirmed its first rate crest by write 103 on each
threshold and its pin crest by 107. For a half turn the hands
require at least 132 steps even on the least restrictive axis and
history. The table gives upper ranges in radians rounded up. Each
pair gives even then odd, with both axes tested separately.

| Seed | Rate, even | Rate, odd | Pin, even | Pin, odd |
| --- | --- | --- | --- | --- |
| 1805 | 2.298 | 2.252 | 2.387 | 2.340 |
| 2805 | 2.160 | 2.213 | 2.244 | 2.299 |
| 3805 | 2.117 | 2.452 | 2.199 | 2.547 |
| 41005 | 2.246 | 2.193 | 2.333 | 2.278 |

For example, the odd hands on 3805 allow at most 0.023802 radians
per active write. Even 107 steps then cover less than 2.547 radians.
Alternatively, keep the half turn and allow the gain per unit of
interval time to vary. Apply the [wing inequality](INTERVAL.md)
at the optical lower limit $\pi/J$. With $U$ the larger wing upper
limit on phase and $L_m$ the middle lower limit, the gain ratio must
obey

$$
 \frac{G_{\max}}{G_{\min}}\ge
 \frac{1+\cos(8\pi/J)}{1+\cos(72\pi/J)}\frac{L_m}{U}.
$$

Over all eight level 4 comparisons the minimum required factor exceeds
2.05 for the rate markers and 1.76 for the pin markers. This is a cost
of retaining the optical interpretation. A variable gain still needs
an independent physical calibration.

On level 3 the last rate and pin confirmations are at writes 52 and
55. The rate marker fails the half-turn comparison on even homes for
1804, 3804 and 41004 and on odd homes for 41004. The pin marker fails
on even homes for 1804 and odd homes for 41004. All other available
comparisons leave the identification open. Seven histories at levels
0 and 1 lack a complete hand window or have $n<2$. The [receipts](flight.json)
keep incomplete histories and counts of stations missing a marker.
The [checks](test_flight.py) also use late and absent pulses and
replay the three deposited level 3 runs with the transit reader.

The result excludes the proposed common unaliased hand together
with the first-crest light calibration on the stated windows. The
first crest could move differently from a null signal. A different
choice of standard, dispersion, incomplete sky coverage or a moving
station changes what this comparison predicts. The pulse and
[quiet records](README.md) reuse randomness and supply no independent
replication of the signs. This result gives neither proper time nor
a particle mass.

## Could unequal optical steps rescue the common hand?

**2b · A bound without a uniform optical step.** For the four level 4
histories let every write advance the optical coordinate by its own
positive amount. Keep the common interval rule, constant hand gain,
sign branches and half-turn marker hypothesis. On every tested
axis the longest step must exceed the shortest by at least 18.4%
for the rate crest and 15.2% for the pin crest. This uses the same
bin limits and their simultaneous coverage. It makes no new sign
selection.

Write $n=2^L$. Let $s$ be the shortest optical step among the first
$10n+1$ writes and $D$ the ratio of longest to shortest. The first
$J$ steps cover at least $\pi$, so $s\ge\pi/(JD)$. Place an origin
at the boundary halfway by **count** through the $10n$ hand gaps
after write one. Every point in the middle bin is within $nDs/2$
of the origin. Every point of the far wing is at least $4.5ns$
away on the opposite side from the interval centre.

For $1\le D<9$ the latter distance exceeds the former. By the
[log convexity argument](INTERVAL.md#the-necessary-change-of-rate)
the least possible ratio of the two phase densities occurs in the
bound with centred interval and limiting full width. The ratio
increases with $s$ at fixed $D$. Integrating over steps costs at
most another factor $D$ because each wing step has length at least
$s$ and each middle step at most $Ds$. A necessary condition is

$$
 D U\,[1+\cos(4.5n\pi/(JD))]
 \ \ge\ L_m [1+\cos(n\pi/(2J))].
$$

Here $U$ is the larger wing upper limit and $L_m$ is the middle
lower limit. On the level 3 and 4 records $J>5n$, so the left side
increases with $D$. The [reader](variation.py) inverts the inequality
and caps the lower bound at 9. Ratios above that cap already exceed
the reported limits. The [checks](test_variation.py) integrate
unequal gaps directly on either side of the centre.

**2a · Calculated drift on those same writes.** The hand and crest
comparison above uses one pulse record per settlement. The drift check
is a calculation on the law. It uses a [quiet run with identical
noise](IMPULSE.md) for each level 3 and 4 pulse history. Write $Y_t$ for
the difference of the two measured rate vectors, $Z_t$ for the
difference of their closing minus opening pin vectors. Common
disturbances cancel. A fixed pin and a separate drift step $h_t$
on each write predict $Z_t=m h_t Y_t$. Estimate each product by
$Y_t^T Z_t/\|Y_t\|^2$. No common slope enters the fit. On all eight
[records](variation.json) the smallest rate norm exceeds 100,000
and the largest residual norm divided by rate norm is below
$3\times10^{-17}$. On each record the largest fitted product divided
by the smallest differs from one by less than $10^{-12}$.

Thus even a separate unknown proportionality between optical step
and measured pin drift on each history cannot supply the required
within-history variation on level 4. The small residuals describe
numerical cancellation under the paired preparation. They imply no
such precision for independent draws. A variable relation between
optical advance and drift, a different gain on the hand or a different
light marker still needs a physical test. Level 3 retains the ties
of the individual comparisons.

## Replay

Under the [same root](README.md#replay) use each pulse run manifest
and the three files named `home.json`, `pass.npz` and `versions.npz`
in its directory. The reader accepts a byte-identical copy in the
corresponding quiet directory or the deposited run with that seed.
It checks each file against the pulse manifest. The impulse is part
of the delivered bundle. The seconds assignment in the release is
unused.

~~~sh
python -B -m model.candidate_laws.unison.round_screen.spectra.identification.flight ROOT flight.json
python -B -m model.candidate_laws.unison.round_screen.spectra.identification.variation ROOT variation.json
~~~
