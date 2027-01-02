# How much does one extra report tell observer 65?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202, seed 1477.**
At receipt 44, observer 65 can predict the order in which three observers
will be paid again. For a timing account the same report is useful even
if 65 saves just one bit, whether observer 8 has reached receipt 56.
It lowers the smallest possible ceiling on handling delays from **32 to
10** times the shortest flight for 65 alone. [Requiring agreement
with reader 3](JOINT.md) raises the minimum to 32. A single table
there works for 3, 21 and 65. Both ceilings are sharp for the first
three receipts. [Keeping later receipts](extended/README.md) requires
up to 164 on these menus. [Overlapping releases](overlap/README.md)
rule out the fixed table. Actual durations remain open.

[Preparation](../RADAR.md) · [Order forecast](PLAN.md) · [Last test](PREDICT.md)
· [Integer proof](timing.py) · [Replay](check_follow.py) · [Three readers](THREE.md)

## What 65 can tell the others

Start before the alternating train on openings A, C and B. On separate
copies add one unit at each occupied working site except 21, 65 and 3.
Only one payment can be moving on a cleared single release. Join each
issue to its receipt by direction and ordinal. Each intervening issue
follows the receipt in the next local journal. This gives a chain of
comparisons without dates from the scheduler. A transfer may stop at a
vacancy. A separate copy registers 8 with 65. The ordinary payments and
purchases agree under the registration and in both traversal orders.
The registration code maps every earlier purchase under the home swap,
including the one at 9 when registering 8.

At 65's **second** new receipt read the latest credit of 8 carried there.
The last three targets below are the **third** new receipts at each
observer. Each forecast precedes all three.

| Report at 65 #44 | Order of third receipts | Report at 65 #45 | Donors per complete panel |
|---:|---|---:|---:|
| 54 | 21 #40 → 3 #97 → 65 #45 | 57 | 15 |
| 55 | 3 #97 → 65 #45 → 21 #40 | 56 | 1 |
| 56 | 65 #45 → 21 #40 → 3 #97 | 56 | 17 |

The first report would fail at donor 92, where 54 changes to 56.
The next payer to 65 is 42 throughout these complete trials. The
three-way order needs more information than the binary timing test.

| Release series | Complete trials | Scope of the check |
|---|---:|---|
| A and C, single release | 66 | 33 of 158 occupied donors per opening. The other 125 never pay 65. |
| B, single release | 0 | 151 silent, six with reports 56 then 57, one with 57 only. |
| A, after one earlier unit | 3,927 | 119 × 33. In 783 cases the earlier payment changes the route from the first reading to the last. |
| A, after 7 and then an earlier unit | 3,597 | 109 × 33. Ten setups touched a protected reader and were excluded before the test. |
| A, after 166 and then an earlier unit | 3,927 | 119 × 33. Both timing tables frozen before this series. |

There were 161 occupied sites out of 6,426 working sites. An empty
site holds the one unit and pays nobody. The 119 earlier donors were
the occupied choices on A whose own release touched none of 3, 8,
21 and 65. Require the same silence of both prior payments on the
two-donor tests. All payments clear separately. Use the original
33 complete launchers, without selecting on their new returns.

**All 11,517 complete trials agree on the order.** The first two
openings repeat known routes. The 33 original donors were known when
choosing the rule. The one-donor interventions never changed which
order was predicted for a given launcher. The last series produced
578 previously unseen full paths, 20 new paths between the nine
readings and 14 new pairs of paths between 65's three readings.
These are controlled repetitions of a finite experiment. They are
not independent samples of universes.

## Two readings of the same two intervals

Write P for 65's interval 43→44 and L for 44→45. Assign a positive
duration to each directed flight and a nonnegative wait to each turn
(incoming neighbour, reader, outgoing neighbour). Keep these tables
fixed across the trials being compared. Add the wait before departure
and the flight, stopping at the last receipt. Use any common units
within a copy. Only L/P needs to transfer on identical local histories.
Each copy can change its origin and unit. This is a restricted model
of intervals along one serial chain.

* **Ordinary book.** If matching complete prefixes at 65 through 45
  give the same ratio, some wait is at least 32 shortest flights.
  A table with all flights one fits even L/P = 1 throughout.
* **With 8 registered.** If matching registered prefixes give the
  same ratio, some wait is at least 10 shortest flights. One extra
  bit at 44, together with the two payers already recorded, suffices
  to attain 10. At 44 the table reconstructs P and predicts L. At 43 the first
  payer 92 and report 54 still allow both entries for that payer.

| First two payers at 65 | Has 8 reached 56 at 44? | P | Predicted L | L/P |
|---|---|---:|---:|---:|
| 40 then 92 | Yes | 12 | 8 | 2/3 |
| 40 then 92 | No | 12 | 34 | 17/6 |
| 92 then 40 | Yes | 38 | 8 | 4/19 |
| 92 then 40 | No | 6 | 34 | 17/3 |

The numbers in this table are from one [integer construction](fixed.py)
in units of one flight. We fitted both constructions on the earlier
paths. On the final series we predicted the payer, report and order
and tested whether the resulting paths still give the assigned
intervals. They do. The receipts verify the paths. They do not
independently measure either table's durations.

### Why no smaller ceiling works

On opening A, launches 40 and 42 give identical ordinary prefixes
at 65 and the identical first path. The second paths start with
the same turn from 92 through 65 to 42. The short one then goes
straight from 42 to 65. The long one returns via 32 extra flights.
Equality of L/P therefore requires the wait on 65→42→65 to cover
those 32 flights and 33 other waits. Registering 8 distinguishes
the copies at receipt 43.

For the richer book compare four pairs. Commas mean separate
cleared grants. All four have identical registered prefixes
within each pair, including the full reports through 45.
The path of L, including the incoming neighbour at its start,
agrees within each pair. Thus P must agree as well.

| Donors on one copy | Donors on the other | Flight counts in P |
|---|---|---|
| 127 | 94 | 2 and 4 |
| 59 | 166, 59 | 8 and 6 |
| 7, 129, 36 | 7, 166, 36 | 4 and 6 |
| 92 | 166, 92 | 38 and 34 |

Add the four shorter paths and subtract the four longer ones,
counting each flight and each turn separately. After cancellation the
only positive coefficient is one wait on 65→92→65. It equals eleven
other waits plus both directions on each of 92–127, 127–164, 127–94,
164–205 and 164–209. Positive flights give the lower bound.
The [journal comparison](prefixes.json.gz) and integer cancellations
are checked on exact records. Waiting that depends on more local
history can change the result.

**A way to distinguish the accounts.** On launch 42 the two
constructions give L/P of 1 and 2/3. An independent local interval
comparison at 65 could separate them. Alternatively a bound below
32 shortest flights on the return wait at 42 would exclude the
ordinary prescription in this class. The differing predictions
cannot be removed by rescaling 65's clock. No range, energy, source
strength or gravitational acceleration has been calibrated here.
OW-26 and OW-27 remain conditional.

## Reproduce

Run `python3 -IBS read.py` and `python3 -IBS check_follow.py`.
The readers use the standard library. They check the compressed
archives by digest of the uncompressed contents, match payments,
test the local prefixes and verify all integer bounds. With the
simulator environment, run the following scripts without arguments
to repeat both traversal orders and compare against the stored data.

```sh
for name in sample acquire follow double reporters prefixes hold
do
    python3 -IB "$name.py" || exit 1
done
```
