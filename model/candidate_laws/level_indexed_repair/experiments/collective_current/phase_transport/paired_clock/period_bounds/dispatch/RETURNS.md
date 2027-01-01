# When does B learn what U counted?

**2a and 2b · Level-indexed repair v0.1.** B predicted two later reports
from U on the bounded Level 202 opening. On whole Level 5 both crossings
came one receipt earlier at B. A second test found a reading that survives
two independent changes to the observers’ instruments. **Wait until the
two consecutive receipts have both been recorded.**

## Two later returns

[Before extending the record](RELAY_PLAN.md) we used the returns on B17
and B29 to forecast B41 and B53. On mask 28, orientation one, B is 65155
and U is 65158 in the bounded patch. On Level 5 they are 2043 and 2046.
Ask when B’s highest known U mark first reaches or passes the target.
Each entry below gives B’s own credit and the U mark it then knows.

| Target at U | Forecast | Bounded 202 | Reverse all priorities on 202 | Complete 5 |
|---|---|---|---|---|
| 38 | B41 learns 38 | B41 learns 38 | B41 learns 40 | B40 learns 39 |
| 50 | B53 learns 50 | B53 learns 50 | B53 learns 52 | B52 learns 51 |

All fourteen directed payment matches in the plan held on the original
decreasing-priority cut. Four of fourteen held in each other column.
Reading one credit earlier misses both original crossings. On Level 5
it would locate the crossings while still getting both values wrong.
These are exact returns on particular books. The extrapolation assumed
recurrence. No claim of independent random trials is involved.

## Change one receiver at a time

Interchange two payers at U, B and W. Independently interchange two at
B, Z and U. Other priorities stay unchanged. Here W is the neighbour
at (−1,2), Z is at (−2,−1). The following comparisons use the same
mask 28 opening.

| Switch | B marks at U37, U38 | U marks at B41, B42 |
|---|---|---|
| Neither | 39, 39 | 38, 40 |
| U only | 36, 39 | 38, 40 |
| B only | 39, 39 | 40, 40 |
| Both | 36, 39 | 40, 40 |

At B the report via Z competes with a direct payment from U. At U,
B’s payment competes with W’s. No issue separates the two receipts in
either book. The highest known mark after the pair is the maximum of
the old and incoming marks, independent of their order. This explains
the invariance given those inputs. Predicting the values still requires
the actual senders and their readings.

[Before testing three further masks](ORDER_PLAN.md) we fixed the early
B–Z comparison, both later pairs and the response to each switch.
On masks 19, 22 and 25 all **48 of 48** marks at the second receipt
matched, compared with **24 of 48** read one receipt early. The predictions
for the first readings including the switches and all **72 of 72**
specified directed payment matches also held. Counts cover three masks,
two later comparisons and four settings, with two final marks and three
matched contacts each. The two collars are checks on the same trials.

## What follows about elapsed intervals?

Use the [second plan’s](ORDER_PLAN.md) r and s. For instance take r = 39,
s = 38. With the B switch on, U’s payment after s−2 reaches B at r−2.
B’s return after r reaches U by s. U’s next payment after s+2 reaches B
at r+2. Write w for B’s wait from r to dispatch. On either setting of U,
any strictly increasing dating in compatible units must obey

    U(s) − U(s−2) > B(r) − B(r−2) + w
    U(s+2) − U(s) < B(r+2) − B(r) − w.

If the two B spans are equal, U’s first span is longer. **Uniform receipt
durations at both readers fail even with separate units.** The test
requires no A clock, repeating periods, minimum flight, equal light speeds
or clock origins. This inequality uses the extra preceding direct match,
checked retrospectively. On the original B order the outer B credits are
r−1 and r+3 instead. Applying a bound from the wrong order would change
the conclusion.

On the original seven-payment route one can also test the timing of the
[third issue](OFFSETS.md) without A’s rate. Put n = 12, 24, 36 or 48.
The first interval L from U(n) to U(n+1) contains B(n+2) to B(n+3) and
its wait w. The next interval S ends at U(n+2), whose news reaches B
via V, A, Y and Z by B(n+5). With equal B gaps δ,

    S/L < (2δ − w)/(δ + w).

A wait of at least half a gap forces S < L. U has no intervening issue
to transmit a timestamp from inside S. An independent measurement of
S/L is still missing.

## Can travel time alone date the ordered receipts?

Consider the U switch with B unchanged. Follow the indicated four
connector payments. Here numbers count **operations**, including issues.
An arrow is a payment. The step between two arrows is a signed interval
on one local book and can run backwards.

    B54 to B52 → X50 to X52 → P51 to P53 → Q54 to Q49 → W49 to W50
    B54 → U50, W50 → U51    (interchanged on switching U)

Here X, P and Q are at (−3,0), (−3,1), (−2,2). Add the five signed local
intervals and the four issue-to-receipt delays along this line. Then add
W’s final delivery delay and subtract B’s. Every intermediate date
cancels. The result is the date of W’s receipt at U minus that of B’s.
It is positive before the switch and negative after.

Call the eleven signed terms Dᵢ and D′ᵢ, and the two positive gaps at U
g and g′. For **every** relative scale k > 0 the triangle inequality gives

    Σ |Dᵢ − kD′ᵢ| ≥ g + kg′.

No change of clock origins fixes this. If the outside intervals and
four connector delays transfer, at least one final issue-to-record
delay must change by at least half the right side. A local recording
delay can explain this. The comparison does not locate an unrecorded
instant of arrival or establish gravitational delay. The [checker](switch.py)
also verifies the reversed sign around U, V, A, Y, Z for a B switch and
checks both identities again 24 and 48 operations later.

## Replay

Run `python -IBS relay.py` on the [recorded books](returns.json.gz).
Run `python -IB relay.py --replay` with the reference engine to repeat
all settlements. The [reader](relay.py) checks the first 85 books against
the original training prefixes, uses separate matched A–B, C–B and U–B
registrations for the first test and U–B for the second, and decodes each
priority back to the actual payer. The acquisition cut is 80 half-services.
Both scan orders agree, including radii 54 and 58 on bounded 202.
The switch comparison also checks the entire settled payment tape
outside U and B, and the unchanged reader’s own full tape and reports when
only the other one switches. Half-services select a prefix only.
