# A pair leaves 67 and comes back three receipts later

On a complete Level 1 sphere, 67 recorded two incoming payments
at credits 509 and 510. Two went out. The two streams met at 54,
14 and 107, then returned to 67 at credits 512 and 513.
**Either route through those meetings took 164 payments.**
The receiver saw one more payment along the way, at credit 511.

These are ordinary settlements of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. There were no prepared guides, later grants,
inserted delays or source tags for the two streams. A collective
reading of the books supplies a cut for comparison. No inhabitant is
assumed to know the simultaneous contents of distant books.

* [One clock and three neighbours](echo/README.md) tests whether the same dates explain every return.
* [Ten closed books](HIDDEN.md) test forecasts from outside.
  On six fresh openings 35 neighbours predicted 120 of
  132 departures uniquely. Five extra first issues resolve
  the remaining choices across both groups.
* [Seven stations](MOMENTS.md) give the location of every
  shortfall without revealing their own counts. One pair
  [meets again](REUNION.md). A receiver outside both routes
  distinguishes where the right gap was filled.
  [Matching the original books](ALIGN.md) recovers the
  occasion of the reunion without laboratory timing marks.
* [The entire local record](PREFIX.md) through credit 90 at
  123592 leaves two replies possible. One bit from 123599
  distinguishes them. [Transfer comparisons](DRIFT.md) bound
  how well a clock can agree with the neighbours.
* [The neighbours' return clock](REPLIES.md) recovers 204
  withheld intake histories on ordinary traffic. All 84
  predicted silences have a four-payment return.
* [Two panels in one settlement](MIRROR.md) compare a pair of
  payments with two missing payments in busy traffic. A door
  shared by the branches explains why adding the single runs
  fails, even when the branches visit at different times.
* [Six readers](CADENCE.md) locate 3,281 deliveries with one
  contact hidden. Four payments exclude a fixed positive clock
  increment per payer. [Changing one branch](CROSSING.md)
  changes a later reply to an outside reader even when the
  first response matches the control.
* [Two branches](JOINT.md) predict the ticket numbers that meet
  in a withheld book, including eight fresh cases on physical
  Level 202 windows. A wider signed detector can count earlier
  traces at the meeting.
* [A gap and the following payments](GAPS.md) can be recognized in
  a single ordinary settlement. [A five-contact passage](PASSAGE.md)
  gives identical readings on matched openings from Level 7
  through 202. Two returns put a limit on clock calibration.
* [The first short intake](SHORT.md) lets four observers predict
  which neighbour will make the first extra payment on a funded
  copy. [Two outside groups](INPUT.md) can recover the amount from
  a single settlement when the first response cannot distinguish it.
* [Doors alone](DOORS.md) recover both locations and all subsequent
  directional counts when at most two units remain. Three can leave
  identical door readings despite different sources.
* [Timing the return](CLOCK.md) compares two intervals of three
  receipts at 67. If directed contact delays repeat, the later
  interval lasts 82 times as long as the first.
* [Which ticket was it?](TICKETS.md) lets the delay depend on the
  payers at both ends. The interval at 67 can then change. Three
  neighbours still read 82 units under separate calibration.
* [Can the dial run by itself?](DIAL.md) tests the three sectors
  against measured return counts. Under repeatable delays the two
  new bounded Level 202 openings require hundreds of phases of a
  freely running unitary clock.
* [Search on completed records](SURVEY.md) explains how we found
  returning pairs and why the first survey needed a prospective test.

## 2a · Predict before the last payments

[Plan](LIVE_PLAN.md) · [Native runs and prediction](live.py) ·
[Books and forecast digests](live.json.gz) · [Independent tracks](tracks.py)

In the ordinary stock-four opening each worker retains its last
unit. Its current excess over one is three plus its receipts minus
its issues. At the first committed cut when these counts sum to two,
pause the law. This test assumes access to all these local counts
at a common cut. The pause supplies no duration. A run that skips
two or leaves its units on opposite lanes would have no forecast.
All 128 fresh runs reached the cut with the two at distinct stations
on one lane.

Take the last paid side from each book. Its cyclic successor
specifies the next payment. Every worker must already have paid
because a silent worker would retain at least three extra units.
The reader knows each current credit and each receiving order.
It knows neither the final doors nor the subsequent entries.
Predict the complete remaining sequence of outlet and inlet slots
for every observer, including empty sequences. Save a digest of
the prediction before resuming the same native run. The digest
checks reproducibility. The order of operations in the acquisition
establishes which data the reader used.

Each travelling unit at a worker pays its next neighbour. If two
arrive together, the worker pays the next two in cyclic order.
The other workers start that exchange with no excess. A collector
ends the corresponding track. Repeating this construction predicts
both the sequence of contacts and the local credits at meetings.
The control gives each arm a private copy of the initial doors.
A payment on one arm then leaves the other arm's choices unchanged.

| Fresh whole spheres | Level 1 | Level 2 |
| --- | ---: | ---: |
| Settlements | 64 | 64 |
| Correct slot sequences, counting every station on every run | 10,112 | 40,832 |
| Observed entries, all predicted | 47,544 | 220,920 |
| Runs with a meeting | 22 | 21 |
| Runs with a further meeting after the split | 3 | 6 |
| All meetings | 30 | 29 |
| Private copies give the same first meeting | 6 | 3 |
| Private copies predict a meeting where none occurs | 16 | 14 |
| Neither predicts a meeting | 26 | 29 |

The first meeting comparison uses the receiver, both payers and
the number of matched transfers along each arm. The two private
copies are a calculation on the opening readings. Their success in
9 of 43 positive runs and 55 of 85 runs without a meeting shows
where the first meeting alone leaves them tied. They share the
same detector convention. No model of random initial settings is
assumed. The counts apply to seeds 2901 through 2964 at placement 1
with five source masks. Even seeds reverse inlet priority. Seeds
with remainder two or three modulo four reverse traversal.

## 2b · Follow the payments without the predictor

The second reader uses the observers' actual issues and receipts.
Match the first, second and subsequent payments on each directed
contact by ordinal. Both ends must give the same payload. In each
book the initial excesses followed by the receipts fund the issues
in order. With only two excesses on a common lane, each intake
empties on the next visit. Two consecutive receipts therefore
certify a meeting. A single unit cannot make the second receipt
before making an intervening payment.

Start with each first payable issue and follow the ordinal matches.
At a double arrival stop both tracks. From the two new issues follow
two fresh tracks. Which incoming unit paid which exit remains open.
The reader checks that the two paths terminate at the same pair of
receipts and have equal lengths at every meeting, and that all
tickets are accounted for. It does this without the opening doors
or the predicted paths. The two readers agree on every receiver,
its local credit, the payers and the two lengths.

### The return on seed 2942

The opening comparison found one extra unit each at 75 and 105.
The separate copies would first meet at 45 after 24 payments per
arm. These are the meetings the books actually confirm.

| Receiver | Second credit | Payers | Payments on either arm since the preceding split or start |
| --- | ---: | --- | ---: |
| 67 | 510 | 76 and 106 | 26 |
| 54 | 533 | 49 and 51 | 69 |
| 14 | 563 | 9 and 11 | 40 |
| 107 | 480 | 66 and 110 | 25 |
| 67 | 513 | 70 and 106 | 30 |

Credit 511 at 67 came from 76. Station 67 paid 106, which paid it
back at 512. Station 70 supplied 513. Any choice between the two
outgoing arms at the intervening meetings gives the same total
of 164 transfers. No absolute starting credit is compared across
different observers.

**How localized is this?** Between two meetings put the two
paths side by side at equal transfer counts. At each position
count a shortest route between the two stations through working
contacts. Take the largest separation on that pair of paths.
On the eight Level 1 segments these maxima range from 4 to 12.
On the eight Level 2 segments they range from 6 to 24.
This limits localization in the contact graph. There is no
conversion here to spatial distance or an observer's proper time.

The return establishes repeatable paired detections in ordinary
traffic and a test of the shared change in doors. The ordinary
interaction at those doors already accounts for the record.
The comparison supplies no binding mechanism, electric sign, spin
or rest energy. It does not identify a particle species.

## Replay

Run the following here with Python 3.11 or later. The recorded
checks use the standard library. The native acquisitions also use
the law's NumPy and C compiler environment.

```sh
python -IBS read.py
python -IBS read.py --held
python -IBS meetings.py
python -IBS meetings.py --held
python -IBS live.py
python -IBS interval.py

python -IB acquire.py
python -IB acquire.py --held
python -IB windows.py
python -IB windows.py --held
python -IB live.py --native
python -IB interval.py --native
```
