# Can late receivers time two signals from the same contact?

**Both choices can be read at the distant detectors.** On thirteen
settled L2 spheres, homes 0 and 319 recover each choice separately
from 48 reports in either detector group. The reader uses the
calibrated interaction, the other disclosed transfers and the choice
on the other send. Each choice is hidden in turn.
Pooling the measured responses puts the distant centre 8.20 labels
later on the first send and 7.79 later on the repeat. A change of
delay in either direction remains possible.

**The first attempt missed the distant response.** With 32 reports
the distant groups recover 13 of 19 choices on the first send and
9 of 19 on the repeat. Both timing sets span the entire line.
The longer comparison reuses the same records where possible.

**The decoding repeats on 14 fresh reference spheres.** The delay
is less certain. On the first send the new timing bounds also
allow equal centroids. [Independent test](#a-fresh-test-on-reference-spindle)

[Decisions before reading](DESIGN.md) · [Short measurement](pairs.json)
· [Longer measurement](extended.json) · [Detector](choice.py)
· [Uncertainty](read.py) · [Tests](test_pairs.py)

## 2a · What reaches 0 and 319?

These homes verify their complete deliveries independently after
settlement. Each pair of copies counts once. The transmitting
contact and receiving loops are the same on both sends within
a sphere. The receivers use origin labels to match the reports.
They can do this after receiving the history. No observer has
to share an origin of time with any other.

For example, on L2-140093 homes 218 and 289 make two choices at
contact 205 at labels 8 and 96. They both give the negative sign.
The analysis conceals each decision in turn. On the distant loops
the projected sums are −401.05 and −274.49 over the next 48 reports.
Both signs decode correctly. Each loop has a unique address given
by the corner common to its reporting homes. The two bands are
defined by the shortest paths on the delivered corner graph, from
the nearer of the contact's two corners. Include distances one
through three in the near group and seven or more in the far group.
These counts identify detectors. They have no assigned length.

Use the 128 saved Collider experiments with
[weak intermediate reads](../return_clock/README.md) or
[a changed first pulse](../joint_port/README.md). Each instrument
acts only on the hand. Its random stream is separate. By induction
every comparison, transfer and field update is identical to the one
under [reference Spindle](../law.py) at the same booking. We check
the complete repair and every field array against the reference
replay on every selected sphere. No hand sign contributes. Each
measurement is on the recorded instrument. Its equality to the
reference field reading is checked on the law.

| Manifest and L2 seeds in steps of 1,000 | SHA-256 |
|---|---|
| [138093–169093](../return_clock/manifest.json) | 7744cfb6ddb5d62f5131b675355a6d7141e35ce314a2ea22f06f6ffeb937bb8b |
| [170093–201093](../return_clock/repeat_manifest.json) | ae7a1c7a4fbd9c8829f1b336575e29bdd44362ca361a95831d39059aa3de2e90 |
| [202093–265093](../joint_port/manifest.json) | ef344837e00ff11db4fbde6702c4741d5bf1d89d83239327e5ab3b71bb98ae08 |

## 1 · How can the choice be hidden?

Choose the [odd decisions](../../unison_loom/LATE_SIGNAL.md)
whose next appointment compensates the transfer. Reversing the
choice changes the gain on one contact by one unit and reverses
that change at the next visit. No other gain changes. Keep one
pair per sphere under the [fixed selection](DESIGN.md). Check
all four assignments under both legal service orders. Require
identical stopping decisions, equal loads after each block and
identical selection. This leaves 19 pairs. Thirteen have 48
following measurements at both sends.

For choice \(b\in\{0,1\}\) subtract \(b\) from the first gain
and add \(b\) to the next. The resulting ledger is identical
on all four assignments. Pass only this ledger, the first
opening contrasts and the public layout to the field calculation,
with the opposite choice disclosed when needed. It has no access
to the tested choice. In the first experiment the earlier forecast
also hides the later choice. In the longer experiment the later
decision can fall inside the earlier response window.

Compute the two field predictions \(p,q\) for a positive and a
negative choice, using the [loop interaction](../../unison_loom/connection.py).
Read the [unit direction](../spread.py) of the difference perpendicular
to their sum. For a half-difference projection below \(10^{-4}\)
use a fixed quarter turn of the common direction. Project the four
actual loop quadratures onto that axis. Use its orthogonal control
as well. The amplitude comes from the detector. The direction uses
the calibrated field calculation and the disclosed records from
other observers. A single isolated loop cannot perform this decoding.

## What do the detectors resolve?

Guess positive for a positive sum and negative for a negative sum.
Score a tie as a miss. The sign of each tested opening is fair
conditional on the erased settings and the other choice under the
equal-variance Gaussian calibration. If the detector contains no
information about this sign, the number of recoveries on independent
spheres is bounded by the fair binomial upper tail. In each of the
four longer comparisons the chance of all 13 under that null is at
most \(2^{-13}\). This also holds for each separate comparison
using only lags 33–48. These comparisons overlap.

Multiply the projections by the disclosed sign for analysis.
Here \(Z\) is the pooled sum divided by its noise standard deviation.
The time column gives the confidence set for the centroid of the
**expected signed sum** in the stated window. It is measured in
labels after the decision. It can extend beyond the window because
the measurement admits signed weights.

| Reports | Send | Group | Correct | \(Z\) | Control \(Z\) | Centroid |
|---|---|---|---:|---:|---:|---|
| 32 | First | Near | 19/19 | 20.66 | 0.97 | 22.15–26.00 |
| 32 | First | Far | 13/19 | 1.39 | −0.05 | Unbounded |
| 32 | Repeat | Near | 19/19 | 21.85 | 1.89 | 23.40–27.29 |
| 32 | Repeat | Far | 9/19 | 0.79 | 0.30 | Unbounded |
| 48 | First | Near | 13/13 | 34.05 | −0.14 | 33.22–36.59 |
| 48 | First | Far | 13/13 | 12.30 | 0.33 | 37.85–51.01 |
| 48 | Repeat | Near | 13/13 | 35.71 | 0.50 | 33.02–36.20 |
| 48 | Repeat | Far | 13/13 | 14.69 | 0.55 | 37.98–48.54 |

Given the openings and transfer words, the original loop noises
are independent centred Gaussians of variance three. For \(N\)
distinct loops across the admitted spheres at each lag \(i\),
write \(Y_i\) for the signed projection sum. Each has variance
\(3N\) because the axes have unit norm. The longer comparison has
511 near loops and 697 far loops. To test a centroid \(t\), the
unknown mean satisfies \(\sum_i(i-t)\mathbb E Y_i=0\). Retain

\[
 \left(\sum_i(i-t)Y_i\right)^2
 \le 3N\,\Phi^{-1}(0.9995)^2\sum_i(i-t)^2.
\]

Invert this quadratic on the whole real line, including disconnected
sets. No signal strength is supplied. Under the fixed calibration,
the four longer sets together have error probability at most 0.004
by addition, even with overlapping windows. This conditional
calculation omits any cost for choosing the follow-up after the
shorter study. It describes these preparations. It gives no
sampling guarantee for a new population of spheres.

## A fresh test on reference Spindle

The [replication](replica.py) takes 160 new L2 starts from 266093
through 425093 by thousands. The [decision rule](DESIGN.md) and
48-label detector were fixed before reading their responses. Of
these starts, 134 lack a qualifying pair, 12 more stop too soon
and 14 supply both windows. The [complete results](native.json)
list the exclusions, homes, launch labels, signed sums and moments.
The SHA-256 digests of the local run manifests are
`d3b338a0d7b079c4d1439b6b47d90a931e2392ab36b01ffc571a09bb5ffb49ac`
for Spindle and
`48fe465c0c3956640e1721a74d9c242696413bb19fb58ee1358b9fbae297a2cf`
for Loom. Their field files agree byte for byte. Count them once.

| Send | Group | Loops | Correct | Centroid estimate | Interval |
|---|---|---:|---:|---:|---|
| First | Near | 548 | 14/14 | 34.24 | 32.82–35.82 |
| First | Far | 751 | 14/14 | 39.57 | 35.51–45.31 |
| Repeat | Near | 548 | 14/14 | 34.90 | 33.36–36.62 |
| Repeat | Far | 751 | 14/14 | 43.12 | 38.47–49.96 |

Using only the last 16 reports also recovers all 14 choices in
each group. Each one-sided fair tail is at most 0.000062. The
four centroid intervals allow a change of −10.63 to +16.90
labels in the difference between groups. The first pair of bounds
overlaps. The repeat puts the distant centre later.

### Can strong signals on a few spheres dominate the result?

Give each sphere one vote. Within each group on that sphere let
A be the signed sum and M its first moment about label zero of
the send. Count how often A(near) M(far) − M(near) A(far) is
positive. When the observed sums are positive this is the sign
of the distant centroid minus the near one. Shifting both label
origins leaves the determinant unchanged.

If the expected rows are collinear, a fair sign follows under
the Gaussian calibration. Centre the labels and divide the two
coordinates by the norms of the constant and centred lag vectors.
These operations preserve orientation. The transformed errors in
each row are spherical because the two vectors are orthogonal,
and the two groups use distinct loops. Reflect both rows in their
common expected line. The distribution is unchanged and the
determinant reverses sign almost surely. Independence across
preparations gives a fair binomial count for each send.

The determinant is positive on **12 of 14** spheres for each
send. Each upper tail is 0.00647, above the chosen 0.001 cutoff.
This test leaves collinearity in contention. It makes no claim
that every individual sphere has a delayed response.

### What survives a different numerical implementation?

The [standalone replay](standalone.py) runs the full JavaScript
Spindle kernel on those same 14 bookings. It uses revision
`5e1371f8276a9b01989c3dbc855c178da660f31d` of the Collider.
The [replay results](standalone.json) bind manifest SHA-256
`5347eb9c2259fffa69f0ed44a15348200a6ab58de5a8922f700dea83aed54d28`.
All 32 published Spindle and Loom bookings pass the byte comparison
in the standalone service. For the new bookings the reference
experiment used Windows NumPy, while the JavaScript kernel
implements the arithmetic of the published macOS runs. The reader still
computes detector directions in NumPy. Even with the same JavaScript
archive digest, different numerical libraries can give slightly
different timing bounds.

The repair histories agree exactly. Individual loop values can
diverge. On L2-315093, through report 140, the largest absolute
quadrature difference reaches 3.00. The same reader and selection
recover all 14 decisions per group and send in both implementations.
The orientation counts stay at 12 and 12. The second implementation
allows a delay change of −10.69 to +17.02 labels. The replays share
the bookings and supply a numerical check only.

## 2b · Does the measured separation grow?

On the original thirteen spheres subtract the near centroid
from the far one. The two outer intervals
are 1.27–17.79 and 1.78–15.51. The second difference between groups
minus the first is bounded by −16.00 to 14.24. Growth, contraction
and constant delay all survive. This applies to the pooled responses.
A change in pulse shape, detector weights or local clock rate could
move a centroid with a fixed first arrival. A common shift of the
label origin cancels.

These are two emissions by the same contact. There is no commanded
reflection. The [six-station return](../SIX.md) measures a different
quantity. A physical range requires a transfer from response to signal
flight time, calibration of clock rates and evidence about which
sources stay at rest relative to the observers. A larger received
history alone supplies none of those.

## Repeat the reading

Rebuild the three saved directories using the
[joint pulse instructions](../joint_port/README.md#reproduce).
The reader verifies the three pinned manifests and every included
file and receipt. The numerical comparisons use the archived platform.

~~~sh
p=model.candidate_laws.unison_spindle.paired_signals
python -B -m "$p.read" temp/first temp/repeat temp/joint
python -B -m "$p.read" temp/first temp/repeat temp/joint --extended
python -B -m "$p.replica" temp/native --generate "$LDC"
python -B -m "$p.replica" temp/native
node "$STANDALONE/tools/unison.mjs" reference --rer .
python -B -m "$p.standalone" temp/native --generate "$STANDALONE"
python -B -m "$p.standalone" temp/native
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/paired_signals
~~~

Use the earlier Collider pin in `LDC` for the original service
and a separate clean checkout at the standalone revision in
`STANDALONE`. Both standalone commands require the original Spindle
records under `temp/native/spindle` and check the Windows manifest
digest. A replay on another platform can give different field
values and fail this check even when the decoded choices agree.
