# How long can 16 wait before replying to 7?

**2a and 2b · First return on the bounded Level 202 source, seed
1477.** The [ordinary return](../README.md) allowed an extra
whole turn at 16 without changing any payment. A third observer
can now enclose the reply. On a copy with active clocks, **the
reply takes less than one period of 16** under the conditions
below. The periods may differ. Each payment may have its own
positive delay.

The same bound transfers to the original shot for clocks whose
elapsed time at 16 in its own period units depends only on the
local history available through the reply. We checked that history
including delivered clock marks. The transfer concerns 16 alone.
The launcher's history and the later path change.

## The instrument and its control

Use the [registered test](PLAN.md) immediately before buying the
first signal at 7. The ordinary purchase is one unit at 7.

1. On a fresh copy give 9, 35 and 18 seven units each. Give 7
   one unit after the intake containing its first new receipt from
   18. The control omits this one unit.
2. After the intake containing 7's second receipt from 18, fund
   0, 7, 9, 16, 18, 29, 33 and 35 with 48 units each. At that
   point 16 has already replied on the short source. The funding
   is a supplied way to continue the comparison.
3. Clear every purchase. The two sender orders agree. The
   [reader](read.py) independently replays the transfers on the
   [three source preparations](books.json.gz). It matches 112
   ordinary, 110,629 instrumented and 110,533 control payments
   between working stations.

Here are the first operations on the (3,3,0) source. The routed
replacement repeats this comparison. Dots in the equations below
separate observer names from local operation numbers after the cut.

| Reader | Active copy | What changes in the control |
|---|---|---|
| 7 | 51245 then 012345 repeated | The first five become 51452 |
| 16 | 32 then 345012 repeated | The first reply stays 32 |
| 18 | 45 then 201345 repeated | The first 201 is followed by 45 |

On (4,1,1), 16 receives on 3 and pays on 0. The first four
operations at 7 are 5125. There is no immediate return to time.
On the two short preparations the active books give

    18.4 → 7.1 < 7.2 → 16.1 < 16.2 → 7.4 < 7.8 → 18.12.

The control loses a receipt at 18 inside this span. The argument
below uses the uninterrupted sequence.

## What is identical at 16?

In both short preparations 16 starts with 81 receipts and 81 issues.
It receives from 7 on local receipt 82, then pays back through door
2. Its stock reads 1, 2, 1. There is no local grant. Within each
preparation the full earlier bank is common. At the receipt and the
reply the ordinary arm, active copy and control agree on the
journal, directed ordinals, labels, pages, holdings, next door and
latest delivered credits of 0 and 5. These marks are (145,147) in
the ordinary source and (145,146) in the routed replacement.

An [additional control](marks.json.gz) moves the ordinary unit to
0 or 3 instead of 7. In all six comparisons, 7 first receives on
3. The science codes at 16 and 18 stay unchanged and the reference
from 20 still reaches 18 at credit 58. But the marks at 16 change.
For example they become (147,150) and (148,150) respectively on
(3,3,0). A transfer test that compared only 16's payment codes
would accept both. The full reference routes change too.

## Which clock assumptions enter?

* Use an additive dating of comparable durations, with positive
  local gaps and positive delivery times. Origins are free.
* Give each observer a period P of its own, constant across the
  measured window. A fully active repeated six-position word
  occupies one turn, with no silent turns between consecutive
  occupied words. The first clock interval at 18 is part of this
  calibration. At 7 and 16 allow arbitrary extra whole turns in
  the initial response, including the gap before further funding.
* For the two numerical comparisons use [the surviving
  shapes](../opening/README.md), with the six phases divided by
  their period. The active triples of issues start on door 0 at
  7 and 16 and door 2 at 18. Fix those labels through the window.
  The phase mapping and the calibration of occupied words are
  assumptions. The following bounds use the observed order.

## How the later contacts compare rates

The active words above repeat 75, 86 and 68 times respectively.
For each j from 0 through N = 64 add 6j to **every** operation
number in each of these two lines.

    7.7 → 16.3 < 16.8 → 7.10
    7.8 → 18.12 < 18.16 → 7.11

Call the outer fractions of a turn at 7 γ. They coincide on each
shape. Call the two inner fractions ν at 16 and ρ at 18. With
phases 0,a,v,r,s,t in units of the local period,

    γ = s−a = t−v,     ν = 1−r+v,     ρ = 1−r+a.

The time from the first outer start to the last outer end exceeds
the corresponding inner time. The time from the first outer end
to the last outer start is smaller than its inner counterpart.
Thus for either neighbour i with fraction x,

    (N−γ)/(N−x) < Pᵢ/P₇ < (N+γ)/(N+x).

This step uses no assumption about repetition of a transit time.

## The first reply

The enclosing span 18.4 to 18.12 lasts (2−ρ)P₁₈. The enclosed
span 7.1 to 7.8 starts at receipt 5 and ends at issue 2 after
two wraps. It takes at least (2−γ)P₇. Any silent turn would raise
that minimum to (3−γ)P₇. On either grid the upper rate bound gives

    (2−ρ)P₁₈ < (3−γ)P₇.

Thus 7.2 to 7.4 lasts γP₇. Since 16's reply lies inside it,
the lower rate bound gives

    duration at 16 < γP₇ < P₁₆.

There is no room for a whole extra turn. Only the last step of
pricing that reply at νP₁₆ needs the phase of 16's first issue.

For the common family of phase gaps a,b,c,k,b,f the exclusion
extends to **γ ≤ 64/65**. Here ρ = 1−γ+k, so 2−ρ < 1+γ. The
rate bounds give P₁₈/P₇ < 65/64 and P₁₆/P₇ > (64−γ)/64.
At γ ≤ 64/65 we have (1+γ)65/64 ≤ 3−γ and
(64−γ)/64 ≥ γ. The same proof applies. In particular the
[closed predictor bounds](../opening/README.md#a-cost-in-energy-conditional-on-the-predictor)
give 1−γ = a+b+f > 5h/(4ET) in period fractions. A budget
ET/h ≤ 325/4 would suffice. No such budget was measured.

## A second measurement that distinguishes the clocks

On this active copy subtract 16's turnaround from 7's elapsed
time. The sum D of the two delivery durations satisfies

    N(γ−ν)/(N+ν) < D/P₇ < N(γ−ν)/(N−ν).

| Positions | γ | ν | ρ | Bounds on the two deliveries in 7's periods |
|---|---|---|---|---|
| 17 | 12/17 | 8/17 | 6/17 | 32/137 to 32/135 |
| 19 | 13/19 | 9/19 | 7/19 | 256/1225 to 256/1207 |

The intervals are disjoint. Both clocks fit the entire order.
The reader gives each an explicit timing of all payments on the
active copies. No independent measurement of D has yet selected a
row. Using these bounds for the ordinary flight would also require
the two delivery durations in 7's units to transfer in sum.

**What still permits a hidden turn?** Allow one silent turn at the
active witness 18 between its operations 8 and 9. The reader shifts
the reply at 16 and the return at 7 by one turn as well. The whole
payment order still fits. This is why the conclusion depends on
the calibration of continuously occupied records. The test does
not identify those turns with modular time.

There is a second limit even with fully occupied words calibrated.
Keep the phase positions 0,1,3,9994,9995,9997 in 10,000 slots.
Take periods 10,000 at 7 and 18 and 9,980 at 16. An extra turn at
16 alone now fits both active copies. The [explicit assignment](read.py)
gives 1.0009 of 16's periods before replying. Thus the bound requires
some control over the clock shape or relative rates. This example
tests the pilot order, with no fixed delivery requirement.

Run `python3 -IBS read.py` to check the archived comparisons.
Run `python3 -IB acquire.py` and `python3 -IB marks.py` in the
native environment to rebuild the two archives, including the
local journals, delivered marks and both enumeration orders.

A [longer continuation](continuation/README.md) now excludes
the uneven clock's extra turn even with refitted rates. It gives
a separate argument independent of the choice of grid for clocks
that work on all finite extensions.

A [second unit at 7](occupied/README.md) puts both launch and
return inside a complete turn at 7. The comparison with 16 can
now use local ratios of durations even when turn costs vary.
