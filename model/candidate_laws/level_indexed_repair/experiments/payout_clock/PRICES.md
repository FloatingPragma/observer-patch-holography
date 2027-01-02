# Can one clock ratio predict another?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.**
On six releases, matching the time spent on a repeated route
fixes how two observers can price repeated visits in the
class below. They may keep a common charge per gap. One
local ratio at 4720 then predicts another without knowing
that charge or the unit of time. Equal travel times and
the price class are assumptions. The final law remains open.

[Repeated routes](../../openRSI/thermal/shells/REPEAT_LEGS.md)
· [Why a gap count failed](LOOPS.md) · [Replay](prices.py)

## What is compared

Use the [520 single releases](../../openRSI/thermal/shells/COMMON_RATES.md)
after joint clearance on opening 1477, placement zero.
At A = 5170 and B = 4720 count new receipts from one.
A gap begins at one receipt and ends at the next at that
station. Exclude its opening receipt and include its closing
one. Compare the original payments in the chain. For each
gap let $N_j$ be the number of stations receiving exactly j
payments within it. No station receives more than three
on any of these gaps.

Test a separate elapsed reading at A and B of the form

$$
d+w_1 N_1+w_2 N_2+w_3 N_3.
$$

Allow arbitrary real coefficients, constant over releases,
with positive durations. Include a stationary conversion
of units in the coefficients. Origins are free on every
release. This permits any price for a single, double or
triple visit. Within one profile every station with the
same multiplicity carries the same price. A price depending
on the payer, the individual station or its previous history
would be a different test.

On 43 releases the directed leg joining the third receipts
at A and B repeats between their sixth receipts. The
direction and the incoming reports along each repeated
leg agree. Suppose on the following six releases that the
two copies within each release take equal total time,
including waits. Subtract the dates of the endpoints.
The time from receipt three to six at A must then equal
the corresponding time at B.

## Six linear comparisons

Each entry sums the three successive gap counts. Count a
station anew in each gap. These cases come from the archive
and were chosen after inspection.

| Release | A totals for one, two, three | B totals for one, two, three |
|---|---|---|
| 3321 | 33, 18, 93 | 33, 18, 93 |
| 3323 | 21, 10, 29 | 21, 10, 29 |
| 3508 | 19, 10, 25 | 19, 10, 25 |
| 3697 | 35, 17, 91 | 35, 17, 91 |
| 3892 | 22, 8, 24 | 21, 7, 25 |
| 4505 | 21, 8, 21 | 25, 9, 19 |

Append a column of ones to the first four triples. The
determinant is $-16$. Those equations force the three prices
and the gap charge to agree at A and B in comparison units.
Indeed the unknown differences are the three price
differences and three times the difference in gap charge.
The final two rows now give

$$
w_1+w_2-w_3=0,\qquad -4w_1-w_2+2w_3=0 .
$$

Thus every gap has price $cL+d$, where $c=w_1$ and
$L=N_1+2N_2+3N_3$ counts its payments. This derivation
uses no price per payment as input.

## Exactly what remains free

A two-payment gap needs $2c+d>0$. On release 5166 the
first two A receipts at chain positions 8 and 40 enclose
the first three B receipts at 14, 24 and 34. Hence
$32c+d>20c+2d$. Together these imply $c>0$ and

$$
-2<\delta=d/c<12.
$$

This interval is sharp for the stated equalities, positive
gaps and strict order of the two stations' receipts on all
520 releases. In units of c, place each receipt at its
chain position plus $\delta$ times its local ordinal and a
free origin. For every A receipt before a B receipt require
the difference of the origins to be below the difference
of the proposed dates without origins. Reverse the bound
for receipts in the other order. At both limiting values
the replay checks that the lower bounds never exceed the
upper bounds and that each gap stays nonnegative.
Interpolating with the strict placement at zero gives
strict feasibility throughout. Undated events can be
placed in the intervening intervals. Equal durations for
all six repeated legs hold because the corresponding
payment lengths and numbers of local gaps agree.

All 43 equations of this form have the same two free
coefficients. The two counts of payments agree on each
row and both sides span three local gaps. This also shows
why the offset survives. Comparing the third receipts and
then the sixth leaves the same difference in local ordinals.
Six independent scalar equalities are necessary to reduce
eight real coefficients to two by linear equalities alone.

## One ratio for calibration and one to reserve

At B divide the duration from credit 332 to 333 by that
from 333 to 335. Call the results r on 3142 and s on 5873.
Neither release enters the six equalities. The signed
windows at B have matching inputs on these two releases.
The intervening chains give different predictions.

| Release | Positions of credits 332 through 335 | Predicted ratio |
|---|---|---|
| 3142 | 68, 210, 232, 284 | $(142+\delta)/(74+2\delta)$ |
| 5873 | 39, 83, 121, 145 | $(44+\delta)/(62+2\delta)$ |

Eliminate the remaining charge. Both ratios decrease with
$\delta$, so the transfer is increasing in r.

$$
\frac{11}{7}<r<2,\qquad
s=\frac{7r+49}{111-12r},\qquad \frac{28}{43}<s<\frac{21}{29}.
$$

With an independent clock, intersect the measured interval
for r with its predicted range and map the endpoints to s.
A disjoint reading for s rules out the combined premises
at that resolution. The matching reports alone do not time
a leg. Neither ratio has been measured here.
A [different clock](TURNS.md) respects the same repeated
legs yet predicts changes in opposite directions.

Run `python -IBS prices.py`. It checks the original repeated
legs on both priorities and the comparison above. The
decompressed archives `common_rates.json.gz` and
`relay_pair.json.gz` have respective SHA-256 digests
`99582fef992a6241b6d5c72c98fa06553a8a6425bdb2e6c18f8ad950359ff012`
and `3eb99cd0cfe07ed11af1c78702eafdf4ad3224e70229922aa073984d95baf7a3`.
