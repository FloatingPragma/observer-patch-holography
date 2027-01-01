# One occupied turn around the first reply

**2a and 2b · Bounded Level 202 source at q97, seed 1477.** Observer
7 pays 16 and receives a reply **on the second receipt** after sending.
Three receipts complete the turn. Observer 16 answers before recording
another receipt. Those counts are measured. They do not by themselves
say how long 16 waited or how long the signal travelled.

An extra unit at 7 removes two assumptions from the [earlier test](../continuation/README.md).
We need neither a time at 18 nor a repeated phase on a partly occupied
turn at 7. We can also allow the costs of whole turns to vary. The
remaining condition compares how the two observers' later durations
scale against their own first turns.

## The records

Repeat the [pilot](../README.md#the-instrument-and-its-control) with
the [registered change](PLAN.md). After 7's first new receipt from 18,
give 7 two more units in place of one. Keep the later purchases. Dots
below separate a reader from its local operation number after the cut.
Digits 0 to 2 identify issues and 3 to 5 receipts.

| Source | First operations at 7 | At 16 | Where 16 sends its first payment |
|---|---|---|---|
| (3,3,0) | 5 120345 1 | 32 | 7 |
| Routed replacement (4,0,1) with one at 27 | 5 120345 1 | 32 | 7 |
| Changed (4,1,1) | 5 1205 120 | 30 | 29 |

In both short cases the new payment 7.4 reaches 0.1 and the reply
0.2 reaches 7.5. The next receipt 7.6 is the return from 16.
The one-unit pilot began 5 1245. The extra unit fills both gaps.
Both sender orders agree through settlement. The [replay](read.py)
matches 110,812 working deliveries in all three preparations together.
Station 710 now appears in the active books. Every shared station
starts with its earlier stock, hand and neighbours.

On each source, the [information at 16](../README.md#what-is-identical-at-16)
through its response agrees with its own ordinary run, including the
journal digest and delivered marks. On the short sources 16 records
credit 82 at receipt and still has credit 82 when it replies.
The agreement ends where we stopped comparing. The book at 7 changes.

## A finite bound for clocks with varying costs

For j from 0 through 72, 7 sends at Aⱼ = 7.(2+6j), 16 receives
at Xⱼ and answers at Bⱼ = 16.(2+6j). The return is Cⱼ = 7.(6+6j).
Matching by sender, door and ordinal gives 73 enclosures on each
short preparation.

    Aⱼ → Xⱼ < Bⱼ → Cⱼ < Aⱼ₊₁

There is one more outward payment. At N = 73 the next launch 7.440
reaches 16.435 before the reply at 16.440. We have Aᴺ < Bᴺ even
though the next word at 7 is incomplete. Superscripts here denote
the last index N.

Use any effective timing that preserves local order and positive travel
and represents the two clocks' durations up to a constant unit per
observer. This is a condition on a reconstruction. It assigns no
physical meaning to scheduler steps. No shared time zero is needed.

Let p = A₁−A₀ and q = B₁−B₀. These are the first complete turns
between issues on the same door. Each observer can form the following
ratios locally if it has a duration calibration.

| Reader | Fraction of the first turn | Mean cost in first-turn units |
|---|---|---|
| 7 | through the return, z = (C₀−A₀)/p | a = (Aᴺ−A₀)/(Np) |
| 16 | spent handling the request, w = (B₀−X₀)/q | b = (Bᴺ−B₀)/(Nq) |

Write G = b/a. The first reply takes less time than the round trip.
The last launch precedes the last reply, and the first reply occurs
before C₀. Thus

    wq < zp,     Nbq > (Na−z)p.

Eliminating the unknown ratio q/p leaves a comparison of local
readings. The correction uses 7's actual span Na in first-turn units.

    (1−z/(Na))w < zG.

For steady periods a = b = 1, so **z ≤ 73/74 suffices for w < 1**.
It suffices that the mean over the 73 turns equals the first
turn at each observer, even with unequal individual durations. The counts alone
cannot establish those prices.

## How sharp is the finite result?

With steady issue periods and only positive travel required, every
value in **0 < w < z/(1−z/N)** works for each fixed 0 < z < 1.
For equal periods the range is exactly **0 < w < z**. Even fixing
the whole round trip leaves every positive split between travel
and handling available.

To see this, measure in units of p. Put Aⱼ at j and Cⱼ at j+z for
the measured returns j < N. For any w inside the first range choose

    w/(1+w/N) < u < z,     1−u/N < q < min(1,u/w).

Put Bⱼ at u+jq and X₀ at u−wq. This places X₀ strictly between A₀
and B₀, each Bⱼ strictly between Aⱼ and Cⱼ, and Bᴺ after Aᴺ.
Continue B through index 86. For equal periods instead choose q = 1
and w < u < z.

The [reader](read.py) verifies one such complete ordering of these
marks on each source, with every other operation and transfer
included. A strictly increasing piecewise linear map taking the
verified marks to the chosen dates preserves every strict inequality
on the remaining operations. Only the displayed issue periods and
return dates are fixed. Requiring a common flight time, or fixing
other phases as well, would need a separate test.

## What a clock valid on later continuations must predict

The first turns have both ended by 7's third new intake from 18,
at 7.13. In particular B₁ has already paid 7.12. After this intake,
buy another 3(N+4) units each at 0, 7, 9, 16, 18, 29, 33 and 35.
The [service rule][law] retains one unit and spends at most three
per visit. For at least N+4 visits each funded observer can therefore
pay all three neighbours. The lists at 7 and 16 are respectively
(0,16,18) and (29,33,7). Every incoming door is funded. Each full
visit restores the hand and the next intake repeats in priority order.
Induction continues the enclosures for any finite N. This uses the
integer rule with sufficient journal capacity. Only 73 enclosures
per short source were checked in this experiment.

Suppose z and w are determined by the respective histories through
the first complete turns, so later funding cannot change them.
If the elapsed span Na in first-turn units grows without bound
and G can approach 1 or less along those continuations, the finite
inequality gives **w ≤ z < 1**. Indeed a rival with w ≥ 1 requires
G > 1/z−1/(Na) once Na exceeds z. Its excess in relative mean cost
must persist.

To transfer the bound to the ordinary shot requires one more
identification. The duration at 16 through the reply **in units of
a reference turn** must already be fixed by that earlier history,
with the first occupied turn q realizing that unit on the funded
copy. The ordinary history need not contain that turn. Matching
through the reply alone cannot establish this calibration. No
duration at 7 or two-way travel time transfers by this argument.

## Controls that still fit

The [reader](read.py) extends the following assignments to every
local operation and matched payment, with strictly positive travel.
These are rival descriptions of the same orders.

* Put Aⱼ at 12j, Bⱼ at 12j+6 and Cⱼ at 12j+8. Moving X₀ from 2
  to 4 changes w from 1/3 to 1/6. The same eight units to return
  leave four or six for the two flights. Even equal steady periods
  do not separate handling from travel. Alternating a one-unit shift
  on interior issues also allows G = 1.
* Delay the first reply and every later listed mark by 12, keeping
  X₀ at 2. The first turn at 7 doubles, G = 73/37 and w = 4/3.
* Give 7 period 10,000 and 16 period 9,980. Take A₀ = 0, X₀ = 1,
  B₀ = 9,985 and Cⱼ = Aⱼ+9,990. Then G = 1 but z = 999/1,000,
  and w = 9,984/9,980 exceeds one. This fits the finite comparison.

The open measurement is an independent duration for a fraction of
an active turn, with a test of its stability under later purchases.
The first control shows why timing a whole turn alone cannot give
a range, even before connecting it to a source energy or to gravity.

Run `python3 -IBS read.py` for the [archive](books.json.gz) and
controls. Run `python3 -IB acquire.py` in the simulator environment
to repeat both sender orders and compare the ordinary records.

[law]: ../../../../../../../../../../../../../../../../../../../../../../../../../../../SPEC.md#opening-and-service

## Further tests

* [A later enclosure](counts/README.md) rules out fixed positive costs
  per code at both observers through settlement.
* [Equal travel times](flight/README.md) still permit two different
  durations for the first reply.
* [Moving one receipt](insert/README.md) changes the marks 7 sees.
  The earlier budget at 33 predicts how many replies differ.
