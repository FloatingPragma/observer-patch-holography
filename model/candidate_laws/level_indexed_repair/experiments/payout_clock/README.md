# Three local stops distinguish two clocks

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Ask observer 23 to time the fourth, fifth and tenth payouts that pay
observer 40. Two ways to date those same completions both respect the
payment order. One predicts that the short interval takes **less than 18%**
of half the long interval. The other requires **more than 23/39**
(about 59%) using only the marks 40 receives. This comparison needs neither synchronized
origins nor a chosen transmission delay.

These are predictions for an independent clock. The records contain the
payments and carried counts. They give no independent duration. The final
law remains open.

[Forecast](PLAN.md) · [Native books](purchases.json.gz) · [Reader](records.py) ·
[Clock bounds](CONVERSION.md) · [Detector proof](SPECTRUM.md) ·
[Four identical books](TWINS.md) · [Finite memory](MEMORY.md) · [Two endpoint clocks](RATES.md)

## What can two receivers calibrate?

On bounded Level 202 opening 1477, [three observers](TURNS.md)
can compare ratios without agreeing on a clock origin.
If the unchanged parts of their trips take the same time,
one observer's change predicts the order at the others.
Charging for a turn changes a prediction even when the
counts of every directed contact stay fixed.

For a clock that uses only which of three doors agree,
[four independent ratios at 4300](CALIBRATION.md) would
fix the relative durations of 3,414 recorded gaps at
4300, 5170 and 4720. The archive supplies the events.
It lacks those four independent timing measurements.

On the complete Level 4 sphere [4452 compares two trips](NESTED.md).
At 4468 the same two trips form part of a longer route. Ten
readings fix an additive scale that predicts 44 others. Each
receiver reads just four postings. A balance means both returns
arrive before the next issue. Different physical durations can
still give that reading.

The [first comparison](FORK.md) changes the release at the
receiver's first receipt. A [balance control](BALANCE.md) tests
which detours offset each other. The two-receiver test uses only
ordinary openings with no external payment during repair.
An [extra unit at 4410](MARK.md) makes a distinction that was
missing at both receivers visible in their own receipts.

With [seven settings per trip](SEVEN.md), even unknown fixed
balance widths constrain the relative gain in an additive
description to lie strictly between 2/3 and 3/2. A
[midway comparison](MIDWAY.md) reads one trip setting on
the same release as the endpoint. The probe changes 18 of 135
endpoint answers. Two queries on matched copies avoid that
change on this menu.

The [local interval test](GAPS.md) needs no third payment.
Four releases exclude every fixed linear price on the four
counts tested. Counting the gaps between receipts at each
station predicts all 147 returns. A deeper visit leaves
five stations' readings unchanged while all three outcomes
occur at 4468. Including the clock at 4405 predicts those
changes on the same releases.

Restarting those counts on each gap [fails away from the trees](LOOPS.md).
On 520 single releases on a separate bounded Level 202
opening, 5170 and 4720 can always place their clocks in
order. On **each** release another pair contradicts that
assignment in common units. Even free relative calibration
fails for 4947 and 4726 on release 5172.

Keeping each payee's count instead survives the order test
for every positive first and repeat price. Back on complete
Level 4, [one switch at 4466](RING.md) separates those prices.
If the same prices and switch delay apply on short and long
routes, and the answer varies monotonically with their sum
within each pair, the repeat price must be within 0.53% of
the first. The comparison uses four postings at 4468.

Back on bounded Level 202, [six repeated routes](PRICES.md)
give a different prediction. Under equal times on each pair of
repeated legs, pricing visits by their multiplicity leaves only
a common charge per gap besides the unit. One measured ratio
at 4720 would then predict a second on another release.

## How much of the neighbourhood must the clocks read?

On separate [single pulses](LOCAL.md) on the complete Level 4
sphere, observers 5357 and 5521 cannot date even their own receipts
by stationary comparison from all the books within two contacts.
A report from 5530 distinguishes two orders of twelve receipts
when the completed books match. Used early it can be wrong.
With [one source label](LABELS.md), 5357 can predict the fourth
order on all 107 continuing trials from its first receipt. Neither
fourth arrives in 48 others.

## Which comparison needs more than the endpoint books?

The [two-sender test](CROSS.md) uses just 38 units per preparation.
The two receivers keep identical signed books and marks, yet the
order between the senders reverses three times. This forces the
opposite ranking of two interval fractions under stationary
conversion. A local calculation with two extra bits per interior
transfer recovers those orders. The tag is a proposed supplement.

## 2b · What the two observers agree on

Use command one, zero shift and route, thresholds 113 and 118, after the
first clearance. Give 21 and 38 the indicated units together. Give 10
zero (O), one (X) or two (Y) in the same purchase. A launch is a completed
payout at 23 that includes an issue to 40. Match that issue to the receipt
of the same ordinal. Each observer counts locally from the purchase.

| At 21 | At 38 | At 10 | Receipts at 40 through clearance |
|---:|---:|---|---:|
| 5140 | 5140 | O, X | 1542 |
| 5150 | 5153 | O, X, Y | 1546 |
| 6151 | 5153 | O, X | 1638 |
| 5150 | 6147 | O, X | 1752 |

The [plan](PLAN.md) preceded these long purchases. All eight O and X forecasts
held at both receipt priorities. Through launch 1542, O gives `112111`
then 256 copies of `222111`. X gives 257 copies of `112131`.
Each digit counts issues in the payout. At 23 each intake has one to three
receipts and the next payout spends them all. With no grant to 23 the
balance returning to zero marks the completion.

At 40 every receipt comes from 23. Starting with receipt one, every
third receipt prompts a return to 23. The two intervening issues go to
collectors. At receipt $j$ the raw mark of 19 is
$120+3\lfloor(j-1)/3\rfloor$ through the forecast. At 5150 and 5153
**the complete signed book and all 1546 marks at 40 agree across O, X
and Y** for each priority. Yet Y gives `12` repeated 773 times at 23.
It differs from both forecasts at launch two. These nine purchases run
twice test deterministic consequences. Reversing the traversal gives
another implementation check.

## Which duration to measure

The following calculations use 5150 and 5153 through launch 1542.
They followed the forecasts. Use $V_j$ for launch completion at 23
and $R_j$ for receipt at 40. Compare

```math
D=\frac{2(V_5-V_4)}{V_{10}-V_4}.
```

At 40 charge $p$ per receipt and $q$ per advance above the first mark
received, 120. Separately test a supplied reference of 121, the count
at 19 at the cut. At that cut 40 held only 119.
Test $(p,q)=(20,19)$ and $(79,77)$ separately. Use a constant conversion
of units within and across the three purchases. Origins are free.

* **At 23 include the carried mark.** Take the
  [relay rule](../../openRSI/thermal/shells/RELAY_MARK.md) at $\theta=1$.
  Since each issue to 40 occurs at cumulative issue count $3j-2$, removing
  subsequent issues in the same payout gives $V_j=R_j-4p/9$ in one choice
  of origins. Use the same reference at both ends. The raw marks at
  23 agree with the marks reaching 40.
  The replay and paired records check those counts.
  A local instrument needs access to them. Each return fits between its
  receipt and the next completion. Now $D=p/[3(p+q)]<0.18$.
* **At 23 price each signed entry by its peer and direction.** Allow
  six arbitrary positive prices common to the purchases. The denominator
  is one full repeat. The numerator includes twice the price of receiving
  the reply from 40. [Timing the issues](CONVERSION.md#three-stops-with-no-supplied-mark-reference)
  gives $D>23/39$ on O for both priorities and both price choices.
  With the supplied 121 and all three purchases, the reply price alone
  implies $D>0.95$. This stronger threshold requires the extra reference.

Time the three stops on a separate line and propagate its errors to $D$.
An interval wholly between 0.18 and 23/39 excludes both proposals under
these assumptions. Counting the assigned prices again cannot decide.
A change of calibration across preparations would require a new test.

## The relay fails a longer comparison

[Four paths through five purchases](PATHS.md) exclude **every**
common nonnegative price for a carried advance at 19 and the
constant-delay relay at 23. This holds even with free stationary
conversion. Pricing the latest reply actually received instead of
the payment just sent gives an order consistent with every signed
path at 19, 23 and 40. Unequal prices can also work. Both leave
independent clock calibration open.

## What if 19 and 40 both keep this clock?

In [twelve further purchases](RATES.md) both prices fail with
unequal funding if both endpoints use them with a stationary
conversion. A fixed price common to both ends must be one on
the unbounded family in that test. Even then two assignments
agree at all endpoint receipts in O, X and Y at 5150 and 5153
while giving $D=1/6$ and $7/9$ in O at 23. The [origin comparison](RATES.md#a-third-clock-can-still-disagree)
shows what else an observer could measure.

The [two detector comparisons](PROBE.md) need only nine launches
in a smaller purchase. For each clock a different pair of intervals
must give identical response distributions. The independent probe
is a proposed experiment.

## Does a longer signed history suffice?

In [three further pairs](TWINS.md) a change of grants leaves four
complete signed books identical. With either price at 40 the same three
replies at 23 require disjoint interval ratios across the pair. Even
an arbitrary deterministic clock on those books fails. A
[bounded message](MEMORY.md) can carry the extra information needed
to compute the marked dates. This concerns the input to a proposed
clock. It gives no independent measurement of those dates.

## 2a · What a microscopic reader would need

Suppose a fixed passive instrument run autonomously from identical
preparations must give the payout size with certainty at each launch.
Under signed entry prices the [least numbers of occupied energies](SPECTRUM.md)
are **1027 in O, five in X and two in Y**. Under the relay rule with the supplied reference, 54 suffice at the first price and 72 at the second. The constructions
allow different initial preparations for O, X and Y. These bounds concern
the entire hypothetical instrument. They measure neither a particle
energy nor a rest mass. Observer 40 alone cannot tell which preparation
was made.

## Replay

From this directory run each command with assertions enabled.

```sh
python -IBS records.py
python -IBS conversion.py
python -IBS spectrum.py
python -IBS relay.py
python -IBS twins.py
python -IBS memory.py
python -IBS rates.py
python -IBS paths.py
python -IBS cross.py
python -IBS local.py
python -IBS labels.py
python -IBS fork.py
python -IBS balance.py
python -IBS nested.py
python -IBS mark.py
python -IBS seven.py
python -IBS midway.py
python -IBS gaps.py
python -IBS loops.py
python -IBS prices.py
python -IBS ring.py
python -IBS turns.py
python -IBS calibration.py
```

[Acquisition](acquire.py) uses the [same service and opening](../../openRSI/thermal/shells/EXTRA_TEN.md)
as the short purchases. With the native simulator environment and a full
checkout run `python -IB acquire.py` to repeat from the opening, including
both traversal orders. It checks the source hashes, first clearance,
additional purchases and the bytes of the decompressed archive.
The uncompressed SHA-256 is
`f1527fbda981ab54d6c41ab4bbc50db6e15c0463e1ecb4f7448705f7ec459743`.
The [independent payment recurrence](../../openRSI/thermal/shells/warning.py)
replays all eight books and both endpoint mark histories from the saved
opening through clearance. Neither implementation contributes a clock date.
