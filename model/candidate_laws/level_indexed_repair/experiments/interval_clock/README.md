# Which clocks agree on the same paid returns?

On **level-indexed repair v0.1**, ten receivers agree on a relative
clock rate if returns have stationary lengths in a reciprocal metric
with fixed costs at each end. That calibration fails on a lighter
opening. A separate [cover of the receipts](#can-these-clocks-measure-four-volume)
limits what the same clocks can mean for a flat four-dimensional
count model. Proper time remains open. The final law has yet to be found.

[Plan](PLAN.md) · [Clock comparison and error proof](METRIC.md) ·
[A volume test without steady clocks](SPLIT.md) ·
[Recovering the order of pulses](pulses/README.md) ·
[Reference weights and hand advances](reference/README.md) ·
[Law and supplied dial](../../SPEC.md) ·
[Count clock theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## 2a · What the receivers see

In the ordinary Level 3 opening, register 2190 closes its first turn
at receipt 3. At register 2187 the first three closing reports about
2190 are 0, 3, 6. The corresponding reports at 2190 about 2187 are
3, 6, 9. So the first close reporting at least 3 from 2190 is the
second close at 2187. Its mark of 6 has reached 2190 by that station's
own second close. One local turn elapsed on 2190's counter.

A close is every third receipt. For the trial starting at close k,
find the first remote close reporting at least 3k. If it is close j,
find the first local close reporting at least 3j from the peer.
Subtract k from this final local index. These are threshold crossings.
Receivers can skip a value and two starts can share a return.
Only a station's own indices enter a subtraction.

At stock two the same reports at 2187 become 3, 7, 9. At 2190 they
become 1, 1, 7. Starts 1 and 2 at 2190 now both end at 3. Every
strictly increasing dating gives the first interval a longer
duration. A stationary travel and handling time for this counter
fails even with a free choice of duration for each tick. A detector
that requires an exact stamp can lose a reading here.

| Opening | O | Closing reports correct out of 432 | First receipts agreeing with the close prediction | Returns correct out of 108 | Exact interval sets out of 45 |
|---|---:|---:|---:|---:|---:|
| Level 3 | 2302 | 432 | 196 | 108 | 45 |
| Level 3 reversed intake | 2302 | 432 | 185 | 108 | 45 |
| Level 3 stock two | 2302 | 106 | 121 | 40 | 1 |
| Level 2 | 382 | 432 | 195 | 108 | 45 |
| Level 4 | 632 | 432 | 250 | 108 | 45 |
| Level 202 bounded chart | 1338 | 432 | 215 | 108 | 45 |

The [plan](PLAN.md) fixes the predictions for 12 closes and the first
three starts in each direction on 18 links. On a continuous sequence of
full turns, each incoming group contains one payment from each neighbour.
The three succeeding issues carry that whole group. On a link an even
payer's close k reaches the odd receiver in group k+1, an odd payer's
close k reaches the even receiver in group k. Along an odd path of d
contacts the two delays in group numbers therefore add to d. The
shortest path gives the earliest report when this pattern holds on the
relevant paths. The table tests this prediction using the delivered
reports. All ten readers had full turns through receipt 36 on the
ordinary tests, none on stock two. This is a retrospective check.

The [extension to all 16 closes](metric.py) checks all 408 directed
windows whose predicted ends fit. All 408 agree on each ordinary
opening and on reversed intake. Stock two gives 163 agreements, 233
different returns and 12 missing in the prefix. This extension and
the cover below reuse the same data. The counts describe dependent
comparisons with integer resolution.

## 2b · What the observers agree on

Compare the local book orders and match each directed issue to its
receipt by ordinal and carried mask. Take the interval from O's close
1 to close 1+n at O or at one of the three even receivers A. Count an
event at each even receiver's close, retaining both sides in the paths.
If the full turns transmit as above, a close k at u belongs precisely
when both contact distances satisfy

    d(O,u) ≤ 2(k−1)    and    d(u,end) ≤ 2(1+n−k).

The table compares the **sets** for n from 1 to 12 at O and 2 to 12
on the three arms. On six-direction rings the stationary prediction is
the sum in the plan. It gives 91 closed events across six turns and 16
in each consecutive half. At twelve it gives 559. The whole Level 3
sphere gives 562 and Level 2 gives 691. Using the actual contacts
recovers both deviations. The regular formula agrees for the first
seven lengths on Level 2 and eleven on Level 3, and for all twelve
on Level 4 and the bounded chart.

### Can these clocks measure four-volume?

On Level 3, 440 receipts are strictly inside each of two successive
intervals. A flat four-volume clock would require at least 7,040
inside their union's outer diamond. The books give 3,082.
The [split test](SPLIT.md) allows changing rates and motion.
The following complementary test lets the receipt weights vary.

Allow **each individual receipt** any nonnegative weight shared
wherever it is counted. Use the same order and the actual two tips of
each interval. Test the hypothesis that these weighted intervals have
the flat four-dimensional diamond volumes K times the fourth power of
their timelike separations, with one K greater than zero.

The large interval goes from close 1 to 13 at O. Count every receipt on
both sides including the tips. Cover all of them by strict interiors
from close k to k+2 at individual receivers. Each covering interval
may extend outside the large one. The [witness](cover.py) proves each
inclusion by the local order or by an issue before the receipt and a
paid reply strictly afterwards. A reply may be the upper tip. Overlaps
only increase the sum of the small weights.

| Opening | Receipts covered | Participating registers | Two-turn intervals sufficient |
|---|---:|---:|---:|
| Level 3 | 3,084 | 238 | 502 |
| Reversed intake | 3,192 | 238 | 532 |
| Level 2 | 3,818 | 331 | 627 |
| Level 4 | 3,133 | 235 | 505 |
| Level 202 bounded chart | 3,146 | 235 | 563 |

If the large separation is six times each short one, the ratio of
their volumes must be 6⁴ = 1,296. Every cover uses fewer than half
that many intervals. The contradiction survives either endpoint
convention. More generally, if N intervals suffice, at least one short
separation must reach the large separation divided by the fourth root
of N for exact volumes. With nominal separations 12 and 2 and counts
within fractional error e of their volumes, necessarily

    1296 (1−e) ≤ N (1+e).

Where does the duration ratio enter? The books identify each repeated
payment made immediately after a close and the receiving group in
which it lands. If the delay from that payer close to the receiving
close is fixed per directed contact, successive matches one group
apart identify equal intervals at the two ends. On each row these
equalities connect all fifteen steps of every participating register
to O's first step. The reader checks connectivity. This argument
requires stationary transfer on more links than the ten-reader
[round-trip test](METRIC.md). It uses the original books, without
claiming extra installed readers. Interpreting those equal steps as
equal timelike separations also requires stationary inertial clocks in
the flat comparison. Neither stationarity nor inertial motion follows
from the order.

The bound applies to this finite receipt order, these endpoints and
one assignment of weights. The count theorem assumes convergence to
four-volume. It does not assert that these receipts already have that
property. A different event reconstruction, varying delays or a
different physical clock could change the test. The payment records
alone supply no measurement of rest energy.

## 1 · Opening and replay

[Acquire](acquire.py) uses placement 1, seed 1477, stock four unless
stated. Levels 2 to 4 are whole spheres. The Level 202 chart has an
absorbing edge. It is a fresh bounded opening. The [mount](wiring.py)
uses only the contact roster. Every archive contains the options,
opening SHA-256, settlement fingerprint, addresses, contact lists,
priorities, the first 144 compact entries per register where available
and the first 48 clock reports per reader on matched placements.
The two reader slots move between replicas. Check all compact words
at each physical address against the settled original and reverse the
independent traversal on the original. [Books](books.py) reconstructs
each delivered mark separately using causal predecessors.

From this directory run

```sh
python3 -IBS survey.py
python3 -IBS metric.py
python3 -IBS cover.py
python3 -IBS split.py
python3 -IB acquire.py
```

Only the last command needs NumPy and the native C compiler. It runs
each settlement and compares the saved data. Use `--case 3` for the
first exposure alone.
