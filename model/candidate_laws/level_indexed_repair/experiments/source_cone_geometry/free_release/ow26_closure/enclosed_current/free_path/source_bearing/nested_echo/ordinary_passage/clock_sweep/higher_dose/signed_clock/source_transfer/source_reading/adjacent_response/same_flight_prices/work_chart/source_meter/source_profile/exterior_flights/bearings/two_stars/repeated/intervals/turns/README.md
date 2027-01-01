# Counting turns on a returning signal

**2a and 2b · Bounded Level 202, seed 1477.** In its first emission on
the (3,3,0) source, observer 7 twice pays 16 and next hears from 16.
Each time 7 sees the same codes, 1 and 4. The first return takes two
payments and the second takes 26. On the (4,1,1) source the first
return already takes 26. Observer 18 records the [different first
bearings](../../../README.md) on these same shots.

The law gives 7 **twelve additional intervening service opportunities**
on the longer return. Under the timing assumptions below this would
also be twelve additional turns of 7's own clock. A single delayed
reply shows why the physical interpretation still needs a test.

## Hearing the same neighbour twice

Use the [three trains](../../README.md), including the routed control.
Each consists of 64 pairs of single grants to 7 and 20. Take every
departure at 7 through 16 for which the next receipt in that exposure
also comes through 16. Apply the reverse selection at 16. This gives
38 returns at 7 and 19 at 16 per train. Each one uses every link
equally often in both directions. The [route check](routes.py)
consumes both parties' signed operations on the entire exposure before
selecting the returns.

A settled opening has no spendable surplus. One extra unit can fund
only one payment at a time. On each continuing leg the receipt funds
the next issue on the next eligible visit. The lanes alternate.
Between the first issue and last receipt of an n-payment return,
the starting register therefore has n/2−1 intervening sending
opportunities. This counts opportunities inferred from the exchanged
records. The observer's receipt count advances just once.

| Source at 5,12,25 | First shot at 7 | Shot from 7 in pair 63 |
|---|---|---|
| 3,3,0 | 0 then 12 | 0 then 54 |
| 4,1,1 | 12 | 0 then 32 |
| 4,0,1 plus one at 27 | 0 then 12 | 0 then 54 |

The routed control repeats the same signal records. The counts in
the table are for the selected returns only.

## Two occupied turns on paid copies

After the first shot from 7 make a new copy of each preparation.
Give seven units to every reader on a selected path and every working
neighbour, retaining the hands. Both sender orders agree through
settlement. The [planned test](PLAN.md) found two consecutive complete
six-operation words at every reader. Rotate issue labels to start
at the observed first issue. Keep receipt slots 3, 4 and 5 fixed.
The words are 012345 twice or 345012 twice.

| Source | Readers | Funded | Directed contacts on paths | All directed contacts between readers |
|---|---:|---:|---:|---:|
| 3,3,0 | 130 | 174 | 320 | 342 |
| 4,1,1 | 132 | 177 | 332 | 346 |
| Routed | 130 | 174 | 320 | 342 |

Each contact has two matched payments. Give each observer its own
periodic phases, with issues before receipts. Assume the observed
repetitions span one turn each, with no silent extra turns on these
paid copies. If a delivery takes the same time twice, the span between
the two issues equals the span between the two receipts. These links
connect all participating readers. Stability on a spanning tree
suffices to equate the periods T in common units. Origins remain free.
Remove the repeat comparison in both directions on 45's sole link
within the group. Lengthening 45's period by one part in 100,000 now
preserves positivity and every remaining equality.

## A contact outside the return paths rejects fourteen positions

This additional comparison came after the [planned selection](PLAN.md).
Observers 55 and 74 both issue to each other in rotated position 2
and receive in position 4. Their operation numbers give

    55.3 → 74.2 < 74.6 → 55.5 < 55.9 → 74.8

The [two nested intervals](../README.md#what-the-two-observers-agree-on)
force the fractions spent from 2 to 4 to sum to more than one, even
with unequal periods. For a common shape with gaps a,b,c,k,b,f this
requires 2(c+k) > T. The unique earlier minimum 1,2,6,1,2,2 gives
equality. It passes on the selected links alone and fails here.

**Fifteen positions suffice** for the measured contacts under the
[earlier equal-delivery assumptions](../README.md#how-much-of-the-earlier-calibration-transfers).
The gaps are 1,2,7,1,2,2. In half-slot units T = 30 and the phases
are 0,2,6,20,22,26. The reader checks all 115,971 original deliveries
at six units each. On both sizes of source copy 7 and 16 exchange
in two units each way. Other links on the large copies can have
different positive delays. The reader solves for the origins and
checks both observations of every internal contact in the table.
This is a minimum for this family of integer phase gaps.

The [one-flight grant comparison](../../../../../../../../../../../../../../../../../../../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/FLIGHT.md#what-does-the-larger-paid-network-add)
uses this same network. Contact 1 to 2 excludes one clock shape
that fitted the smaller copy. Two other assignments still fit
every measured contact and disagree about flight time at P.

## When the return count would measure time

Write I(u,v) for the phase when u sends to v and R(u,v) for the
phase when u hears from v. One of the paired issues on the paid
copy is in the following turn. Adding the two directed delays
cancels the origins and gives

    D(u,v) + D(v,u) = R(u,v) + R(v,u) − I(u,v) − I(v,u) − T.

Keep the phases and period on the single-grant experiment. Assume
this **sum** transfers for each link, and the intermediate observer v
forwards to w at its first eligible phase after hearing from u.
Its local interval is T + I(v,w) − R(v,u). Each return pairs all
its directed legs with reverses. Adding the n−1 local intervals to
the n/2 delay sums cancels every internal phase. At the starting
observer s with neighbour p, the elapsed duration is then

    R(s,p) − I(s,p) + (n/2 − 1) T.

Thus differences in the table require no numerical phase choice.
The [reader](read.py) constructs compatible dates for all 171
returns and checks every relay. This is a conditional prediction,
with no independent elapsed-time measurement on the free shot.

For a control, wait one extra period after the first receipt and
shift the entire remaining single-grant sequence by T. Every local
phase, delivery duration, code and matched ordinal survives. Repeating
this gives arbitrarily long durations. The service rule excludes
skipping a payable visit. Identifying a visit with a physical turn
would exclude the rival, but needs an independent observer reading.
Alternatively a change in total transit adds directly to the elapsed
time. Neither ambiguity is settled by the count alone.

Run `python3 -IBS read.py` for both archives and earlier clocks.
Run `python3 -IB acquire.py` with the native simulator to rebuild the
[paid records](books.json.gz). These retain twelve operations per
reader and settlement totals and fingerprints. The [single-grant
archive](../../books.json.gz) retains the full exposures.

A [test at the initial opening](opening/README.md) rejects the
fifteen-position clock on a further preparation. It distinguishes
two nineteen-position clocks with the same prediction cost and
bounds the ratio of the two measured contacts' transit durations.

A [third observer](relay/README.md) now encloses 16's first reply
on a copy with a matching local history. Calibrating continuously
occupied words excludes a hidden turn at 16 on the two tested
grids. Allowing a silent turn in the reference restores that possibility.
