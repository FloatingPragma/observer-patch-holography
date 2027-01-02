# Can observer 215 tell two clocks apart?

**2b · Level-indexed repair v0.1 · Bounded Level 202, q97, seed 1477, at25.**
Compare the interval from receipt 9 to 10 at 215 across two purchases.
With buyer 178 it contains 18 payments. With buyer 174 it contains 12.
The same doors mark both ends. Two accounts of duration disagree.

* Give 46 the same duration from 91 to 92 on both purchases and transfer
  the cost of each directed turn. Then 215 has **equal durations**.
* Transfer positive turn costs from the split payments below. Then
  215 has **six extra units** with buyer 178. The unit is half the cost
  of a particular round trip. Even an unknown fixed difference between
  the two receiving doors cancels.

A [second signal at 215](pilot/README.md) now distinguishes the
two launches. Its use for the unassisted experiment depends on
which durations transfer when the signal is added. No phase
reading enters the calculation below. Proper time and the final
repair law remain open.

## Why this pair?

Use the [single purchases](../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/LOOPS.md)
on the retained source. Match contacts by payer, payee and ordinal.
For each journey from 46 back to 46, count one turn $(a,b,c)$ for
a receipt at $b$ from $a$ followed by payment to $c$. Include the
turn from 31 through 46 to 27. Terminate at the return receipt.
The proposed duration of a turn includes handling and the next flight.

On 178 and 174, removing the interval at 215 leaves **identical turn
counts** on the two journeys. Thus their difference in duration is
exactly the difference at 215. This proves the first prediction without
requiring equal waits on reversed turns. The
[previous sign test](../../../../../openRSI/switch/WAIT.md)
compares 178 with 219. Both the common duration account with the stated
reciprocity and the split payment account put 178 later in that test.

| Buyer | 143 | 174 | 178 | 225 | 219 | 264 | 319 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Payments between receipts 9 and 10 | 14 | 12 | 18 | 18 | 4 | 2 | 2 |

All seven intervals start on a receipt from 260 and end on one from 264.
With the split calibration each extra payment in this table adds one
unit to the difference between intervals. This is a consequence of the
equations below. No uniform price per payment was imposed.

## The calibration records

On copies of the retained preparation after the meter closes, each of
[32 buyers](acquire.py) makes 240 purchases of two units. Ordinary
service settles between purchases. Use the two issues of a buyer or
a later pair of issues after a pair of receipts. Trace each branch
through single receipts followed by single issues. Stop at four payments
or at a joint intake. Keep pairs that meet again in one intake followed
by two issues. The search was exploratory.

The two issues matter. Only two new units can move above the settled
balances. A first receipt at an empty home could wait for another
receipt, but the two together could then fund only one issue. Two
issues after two receipts require a retained unit and joint arrival,
since the first receipt alone would otherwise have triggered payment.
[Matching the local books](records.py) gives 1,258 occurrences of
513 distinct path pairs. Neither repair round nor elapsed time is
read from the simulator.

## Which durations follow?

Let $t(a,b,c)>0$ be a transferable duration. Let $S(p)$ sum it over
the interior turns of path $p$. Each retained pair $p,q$ begins at
one home and ends at another intake together. Assign that intake a
single date and let $L$ be an arbitrary difference in first payments
for the starting home and ordered door pair, changing sign on exchange.
The calibration hypothesis is

$$ S(p)-S(q)+L=0. $$

The 513 equations have rank 468. Use the journey of buyer 178 at 69.
Write $X,Y$ for the durations from receipt 47 to 48 and 48 to 49.
There are 36 and six steps. [Integer elimination](timing.py) gives
$t(a,b,c)=Y/6+f(c)-f(b)$ on all 67 turns of the 17 returns to 46.
To check this, set $f(69)=0$, obtain the other offsets along a tree
and reduce all 67 residuals against the measured rows. On each closed
trip the offsets cancel. In particular $X=6Y$. The 48, 42 and 24
payments of buyers 178, 174 and 131 give different totals at 46.
The hypothesis of equal totals fails in this class. Matching one
ratio of the earlier extremal examples does not validate that fit.

The [integer weights](weights.json) give an independent check.
In lexicographic order of the distinct pairs, starting at zero, the
weighted sum equals the stored denominator times $X-6Y$. If every
calibration residual has magnitude at most $\epsilon$, this gives
$|X-6Y|<99.28\epsilon$ for positive $\epsilon$. Transfer errors in
$X,Y$ contribute separately, at most $e_X+6e_Y$. The records supply
no bound on these errors in physical units.

## Let different doors delay registration

Add a free difference $R_h(a,b)$ for the last two payers at receiver
$h$ to each equation, with the same sign convention as $L$. This
allows raw arrivals at different times to register together. The
rank becomes 495. Define $B(u,v)=t(u,69,v)+t(69,v,69)$ and
$U=B(96,96)>0$. The unit used above is $U/2$.
[Four exact row reductions](receivers.py) give

$$
X+B(96,44)=19U,\qquad X-B(44,96)=17U,
$$
$$
Y+B(98,96)=4U,\qquad Y-B(96,98)=2U.
$$

Thus $17/4<X/Y<19/2$ for the **raw** intervals. Both limits are
sharp. Set $t(a,b,c)=1+g(b,c)-g(a,b)$. Give the incoming contacts
from 44 and 98 at 69 offset $1-\delta$, the one from 96 its negative,
and all others zero. No two special contacts are consecutive. With
$0<\delta<1$ all turns are positive. Choose launch corrections equal
to the starting offset differences and receiving corrections opposite
to the ending differences. All rows cancel. Taking $\delta$ to zero
and reversing all offsets gives the two limits.

For the **registered** intervals, assume the same differences date
isolated receipts too. The rows imply
$X-R_{69}(44,96)=18U$ and $Y-R_{69}(96,98)=3U$.
The registered ratio is then six. At 215 the rows give
$2(E_b-R_{215}(260,264))=n_b U$ for every buyer in the table,
with raw interval $E_b$ and payment count $n_b$. Subtraction removes
the correction even without interpreting it as an isolated delay.
The second prediction still requires the turn costs to transfer
from two-unit releases to one-unit probes.

## A hidden destination tests order

After the [plan](PLAN.md) we bought one unit at 178 and settled.
From this preparation each buyer made 64 successive two-unit purchases
on a separate copy. Repeat after source withdrawal. Hide each of the
24 destination books in turn. Use the [opening words](blind.py)
elsewhere to follow two simple branches to that destination. Compare
their predicted arrival order with the two receipts after opening
the book. This is a retrospective test with the destination withheld.
The selection may inspect other books after an arrival.

| Source | Eligible | Distinct pairs | Earlier / tie / later calls | Correct | Abstain | Distinct called pairs |
|---|---:|---:|---:|---:|---:|---:|
| Retained | 98 | 70 | 40 / 16 / 36 | 92 | 6 | 66 |
| Withdrawn | 100 | 75 | 41 / 12 / 39 | 92 | 8 | 67 |

Always picking the lower first payee wins 46 and 47. Always calling
a tie wins 16 and 12. **Counting payments gets all 198 right**, including
the abstentions. In fact the equal turn assignment solves every short
comparison since its two branches have equal counts. Every forced sign
must agree with that assignment. This order test cannot select a
physical clock. The interval comparison at 215 uses a separate reader.

In fact branch equality in payment counts is guaranteed here. The
two issues leave together, and each single receipt followed by a
single issue advances one opportunity. Reunion with two issues
requires the same intake. Thus both arms occupy the very same
opportunities. The rank restricts the proposed transferable costs.
It gives no independent evidence for their transfer. Give each
opportunity any positive duration. This preserves every reunion
and lets disjoint stretches such as $X$ and $Y$ have any positive
ratio unless one also imposes a transfer rule.

## Replay

Run **python -IBS read.py** here for the archived records and integer
proofs. Run **python -IB acquire.py** with the native prerequisites of
the source experiment to repeat all purchases in both traversal orders.
The replay compares every book and purchase ticket between traversals,
checks the earlier meter and verifies each series digest. The archives
keep the first purchase witnessing each short comparison and all eligible
test purchases. The calibration and preparation are supplied. None of
these counts estimates a population frequency or a whole Level 202 run.
