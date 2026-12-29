# How long is a step between two receipts?

**On level-indexed repair v0.1, observer 2198 counts one receipt,
2290 counts two and 2276 counts three for the same signal interval
under the calibration below.** Each identifies both ends of its
own interval without assuming a steady clock. Two other preparations
show why that calibration cannot give positive time to every receipt.
The final law and a calibration of physical proper time remain open.

The [independent return test](SILENCE.md) finds an interval that
the compact book misses entirely. A credit delivered to the same
receiver by its sixth receipt predicts which later block carries a
distant signal. The [clock comparison at 57 and 34](CALENDARS.md)
tests whether these counts can serve as steady clocks in a
different experiment. Four of those payments exclude every fixed
nonnegative weighting of receipts from the other doors under the
stated clock windows and constant travel time.
On a separate [optical guide](CATCH.md),
D and X recover the number of transfers before capture with at most
thirteen binary readings on repeated copies. The catcher records
one receipt for every tested length.

The [moving comparison](MOVING.md) puts observers at opposite
ends of a line. Each predicts the other's two return readings.
The [transverse counts](VOLUME.md) fail to give the same time
ratio even in the regular limit. On the same roster, a separate
[one-unit release](ROUTES.md) measures which of five equally
early detector positions receives a payment. The relative
frequencies distinguish the positions up to reflection.

The [single-interval test](single_interval/README.md) follows the nine named closes between one opening and one axial receiver. The [joint preparation test](joint_preparation/README.md) predicts a held detector count under two eight-shell preparation schedules.

## 2a · Read an interval without fitting a clock rate

Choose four marked stations from the [measured panel](REPORTS.md).
Open them together in two pairs. For each receiver the nearer mark
of a pair starts one measured range unit closer than its partner.
Use the first receipt carrying each mark. The payer's matching issue
confirms the marks. There is no need to identify a moment shared by
different observers.

Try a specific signal clock. At range d let the first mark arrive
between d and d+1 signal units after a common launch, with arbitrary
delay in that window. Use one unknown time origin per receiver. When
both marks first arrive on **one receipt**, its date relative to
launch must lie in both [d,d+1] and [d+1,d+2]. Only d+1 works. Two
such receipts give an interval. This argument allows the rate to
change between receipts.

We chose these examples by tracing the previously recorded payments.
The [predictions](COINCIDENCE_PLAN.md) preceded the four-mark runs.
They test a construction on selected records. They give no estimate
of how often such a clock occurs. [Settlements](coincidence_acquire.py)
· [Endpoint books](coincidence.json.gz) · [Reader](coincidence.py)

| Opening | Receiver | First receipt | Second receipt | Dates in signal units |
| --- | --- | ---: | ---: | --- |
| Complete Level 3 | 2276 | 5 | 8 | 2 to 3 |
| Same | 2290 | 5 | 7 | 2 to 3 |
| Same | 2190 | 7 | 10 | 3 to 4 |
| Same | 2198 | 9 | 10 | 3 to 4 |
| Same | 2202 | 7 | 10 | 3 to 4 |
| Bounded Level 202 | 1120 | 3 | 5 | 2 to 3 |
| Same | 1122 | 7 | 10 | 3 to 4 |

The first pair at 2276 started at ranges 1 and 2, the second at
2 and 3. Thus the dates are 2 and 3 even if we hide the numbers
5 and 8. The observed numbers tell us it took three receipts.
A single conversion from receipts to signal units fails across
receivers. Each interval spans one block of incoming receipts.
A block ends when the station starts paying again.

## 2b · What could break this reading?

On the second placement at each level, observer 2276 or 1116 sees
the two pairs first arrive on **separate** receipts 3 and 4. Both
pairs start at ranges 1 and 2. The same bound forces both dates
to 2. No strictly increasing time on every receipt meets that
bound even at one station. The block reading permits the tie.
Restoring the missing units on all four placements separates
the nearer from the farther arrivals in all nine receiver checks.

The reading uses a supplied common start, ranges transferred from
a different opening and a sharp upper delay bound. Widen it by h
and the one-unit interval lies between 1−h and 1+h before imposing
time order. The tie then permits up to h of positive duration.
The test rejects a specific clock interpretation. It does not
exclude physical time passing between payments. A separate local
standard must test those durations on these same records before
using them to price a rest energy. The moving shortages here have
no established species or electric charge.

## Why test coincident arrivals?

The [motion experiment](MOTION_PLAN.md) altered the number of receipts
in each block. Of 4,104 beacon dates, 584 missed the predicted date
by groups of three receipts and 14 by observed blocks. In the
[five-mark test](TIMING_PLAN.md) one arbitrary error is correctable.
Two late marks can still give a wrong date or position.

| Panel | Exact blocks out of 2,052 | Corrected | Wrong | Sixth direction on a copy out of 684 | Mixed ranges, both predictions out of 684 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,968 | 80 | 4 | 665 | 649 |
| Bounded 202 | 1,904 | 146 | 2 | 656 | 608 |

The [three-mark comparison](RATE_PLAN.md) isolates the rate. Each
receiver dates three marks from one direction at spacings of two
range units. There are 19 receivers, 36 openings and three directions
per panel and seed. The second seed also reverses intake priority.
These are repeated comparisons on shared records.

| Panel and seed | Unit rate by blocks | Unit rate by receipt triples | Unique with continuous delays |
| --- | ---: | ---: | ---: |
| 3, 1477 | 2,052 | 2,051 | 2 |
| 3, 2411 | 2,052 | 2,040 | 27 |
| Bounded 202, 1477 | 2,052 | 2,051 | 7 |
| Bounded 202, 2411 | 2,052 | 2,044 | 14 |

With delays of zero or one, all 8,208 readings fix the unit rate.
In 8,058 the offset remains ambiguous. The forecasts cover both
held directions in every case. They offer three possible dates
for each withheld mark when the offset is ambiguous and two otherwise.
All five marks also meet the delay bound against the mounted ranges.

For an affine clock let v be range units per block. With continuous
delays between zero and one, each pair of block dates gives

    2(j−i) − 1 ≤ v (t[j]−t[i]) ≤ 2(j−i) + 1.

These inequalities are sufficient too. The three intervals for the
unknown origin intersect pairwise, so they have a common point.
Only 50 triples determine the rate alone. For example dates 2, 4, 6
allow any v from 3/4 to 5/4. Dates 2, 5, 6 force v = 1. This is a
sensitivity check on the recorded dates. The later coincidence test
removes the affine assumption and retains the bound.

## Reproduce

See [paired reports and motion](REPORTS.md) for the calibration, geometry
and controls. From this directory use Python 3.10 or later. Each
reader checks the saved records. Keep assertions enabled.

```sh
python3 -IBS read.py
python3 -IBS paths.py
python3 -IBS blind.py
python3 -IBS motion.py
python3 -IBS separation.py
python3 -IBS timing.py
python3 -IBS rate.py
python3 -IBS coincidence.py
python3 -IBS silence.py
python3 -IBS reported.py
python3 -IBS calendars.py
python3 -IBS off_contact.py
python3 -IBS catch_clock.py
python3 -IBS moving.py
python3 -IBS axis.py
python3 -IBS moving_limit.py
python3 -IBS routes.py
python3 -IBS single_interval/read.py
python3 -IBS joint_preparation/read.py
python3 -IBS ordinary.py
```

With NumPy and a C11 compiler, repeat the settlements and compare
the uncompressed records. Each acquisition also checks the fingerprint
with the traversal of independent services reversed. Level 202 here
always means the supplied bounded chart with absorbing boundary.

```sh
python3 -IB acquire.py
python3 -IB acquire.py --blind
python3 -IB motion_acquire.py
python3 -IB timing_acquire.py
python3 -IB rate_acquire.py
python3 -IB coincidence_acquire.py
python3 -IB silence_acquire.py
python3 -IB reported_acquire.py
python3 -IB catch_clock_acquire.py
python3 -IB moving_acquire.py
python3 -IB routes_acquire.py
python3 -IB shells_acquire.py
```
