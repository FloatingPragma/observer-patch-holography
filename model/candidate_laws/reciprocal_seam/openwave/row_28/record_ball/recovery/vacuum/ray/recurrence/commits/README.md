# Which new records date the pulse?

**The same four home reports reach both observer 0 and its colour
hand with spacings 1, 2 and 3 productive commits.** The hand learns
each report one local version earlier. At the pulse stations, specific
new home reports also select the two field ages. A clock run between
the reports at the hand turns more slowly at B than at O. Its raw
rate ratio depends on the exposure. The calibrated comparison gives
the same squared ratio **8/9** on both intervals.

[Design](DESIGN.md) · [Native extract](native.json) · [Journal replay](records.py)
· [Joint comparison](read.py) · [Readings](record.json) · [Controls](test_commits.py)

## A shared sequence in the archive

Use [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251),
release **20261203-electric-seams-v1**, run **level202-r3000**, manifest
SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**.
Observer 0 is a = 1597151118. Its neighbour k = 1597151113 is the
hand in the [eight-track test](../../../../../../horizon_response/normalization/INCIDENCE.md).
For each report read the first productive version containing its
original home address and load. The home record is zero for each
observer on its own journal.

| Origin | Native offset | Initial load | Archived version at a | Implied version at k |
| --- | ---: | ---: | ---: | ---: |
| Sender | 1597173417 | 0 | 44 | 43 |
| Other end of 71 | 1597173422 | 2 | 45 | 44 |
| Near | 1597173411 | 2 | 47 | 46 |
| Far | 1597173328 | 1 | 50 | 49 |

The compact extract gives offset, version at a and four times the
inlet slot plus load. The full check verifies the archived central
journal digest and the earliest enrolled load readings at both
ends. Starting at a, the [enrolled path](record.json) goes first
to k, then visits the four origins in order. At **every** vertex on
it the archived version at a equals the path length from a. By the
[renewal rule](../../../../../../../../SPEC.md#renewal-of-an-observer-record)
the first version containing a tag is its shortest enrolled distance.
A shorter path from k would shorten the path from a. The displayed
suffix gives the matching upper bound. This proves the entries at k
and supplies one new tag for every intervening commit. A version can
contain many new tags.

There is even a tie. The path via k enters a through slot 2.
All four archived reports were credited to slot 0 by the routing
rule. The common tags do not identify a uniquely traversed signal
path. They record **initial loads**. In particular the two electric
shots differing at 71 have identical home reports. Version numbers
at a and k cannot be subtracted to infer a propagation delay between
their clocks.

## A stop triggered by a fact

Start the free comparison at the home record in a joint replay.
Stop a fresh copy when the designated tag first enters the local
journal. The [native program](../../../../../../../../engine.py)
reconstructs these commits on the union of the enrolled balls of
radius three around the four origins. No omitted edge can affect the
first three versions there. Opposite dispatch orders give identical
deliveries, including the native slot and the supplier. Count one
tick per productive version under c6.

| Clock owner | Stop at the first report of | Commits | Outward electric change | Last advance omitted |
| --- | --- | ---: | ---: | ---: |
| Sender | 1597173410 | 2 | −41/27 | −7/3 |
| Sender | Near | 3 | −95/81 | −41/27 |
| Near | Other end of 71 | 2 | +1/27 | 0 |
| Far | Near | 3 | +1/243 | 0 |

These are differences of means between [matched openings](../sender/README.md).
Near holds the second endpoint of 51 and reverses the published
orientation. Far can hear the electric response before receiving
either source load. The home records select appointments. They convey
no decision about the electric transfer.

The [independent decoders](../README.md) locate these appointments
from the field and check the two receiver hand counts. The prepared
joint run uses c3, one advance per productive comparison, and a
common release. The omitted-step control leaves every journal
unchanged. The archive supplies both the central journal and a
separate sharp field history. The coincident instrument readings
are calculated follow-ups. This tests a realizable correspondence,
without inferring a synchronization from separate files.

## A hand operated by those commitments

At k initialize a hand when the report from 1597173422 first arrives.
Give it one [colour visit](../../../../../README.md#2-how-fast-do-two-hands-separate)
at each subsequent productive commit. Take quadratures on separate
copies when Near and Far first appear. Each visit uses a fresh pair.
The hand itself persists. Compare the balanced O and the selected
B preparation on separate trials. Their registered preparation uses
the enrolled path k–a–b–j, repeated stocks and selectable frames.
It requires new prepared inputs at the apparatus. The archived loads
stay fixed as initial history. Neither colour trial is in the archive.

On B the partner filter passes three quarters of attempts. Keep
that preparation record and use the surviving pairs as inputs.
The clock comparison starts with a prepared supply. It excludes
the time to make this supply. A chosen local coupling makes a new
commit run a visit. Reading the same version again has no effect.
Omitting one visit in the second interval changes the last decoded
total from 5 to 4 and the late rate to two thirds of its earlier
value. No journal entry changes.

For opposite preparation shifts of size d and probe exchange h let
$z=0$ at O and $z=1/3$ at B. Put $N=\sqrt{1-z^2}$. Independent pair
signs set the frames. A single visit multiplies each $X-iY$ by

$$
C_±=\cos^2(h/2) + i\sin(h)(z\cos d ± N\sin d)/2 .
$$

From successive complex readings divide the phase change of each
arm by the number of new commits between them. Call the two
answers $ω_+,ω_-$. Each arm turns by less than π over either
interval. With the same visit at each commit the two rates agree
between intervals. A calibrated one-visit mark also decodes the
total from 0 through 5 from the complex readings alone.

| d | h | Difference at O, radians per commit | Difference at B | Squared B/O |
| --- | --- | ---: | ---: | ---: |
| 1/4 | 1/16 | 0.01546747 | 0.01458142 | 0.88871166 |
| π/6 | π/3 | 0.56206980 | 0.51863812 | 0.85142884 |
| π/2 | π/3 | 1.04719755 | 0.99696087 | 0.90635637 |

The last two bracket 8/9. The code encloses the arctangents with
rational bounds on the radicals and the alternating series through
degree 33. Absolute sign errors below 0.0001 keep each comparison
on its side. The hand magnitude exceeds $(3/4)^5$ on the two tests,
so each measured phase errs by less than 0.001 radian and the error
on a rate difference is below 0.002.

Taking the difference of **tangents** instead gives
$2\tan(h/2)N\sin d$. Squaring its B/O ratio gives 8/9 at all three
settings and in both intervals. This measures a response coefficient
of the prepared colour pair per contact. It is insensitive to which
of the two raw angular ratios straddling 8/9 was obtained. The
eight-track inference needs an upper bound on the **physical**
squared lapse. Neither identifying a clock with its contact setting
nor choosing a favourable exposure establishes that inequality.
The same k hosts both preparations. A proper interval or two
independently identified stationary stations would require further
evidence.

Run in RER. The first command uses the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.recurrence.commits
d=$(printf %s "$m" | tr . /)
root='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.records" "$root" | cmp - "$d/native.json"
python3 -B -m "$m.read" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
