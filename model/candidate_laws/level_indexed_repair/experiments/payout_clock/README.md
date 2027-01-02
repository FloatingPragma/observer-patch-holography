# Three local stops distinguish two clocks

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Ask observer 23 to time the fourth, fifth and tenth payouts that pay
observer 40. Two ways to date those same completions both respect the
payment order. One predicts that the short interval takes **less than 18%**
of half the long interval. The other requires **more than 95%** when
the two-unit control is included. This comparison needs neither synchronized
origins nor a chosen transmission delay.

These are predictions for an independent clock. The records contain the
payments and carried counts. They give no independent duration. The final
law remains open.

[Forecast](PLAN.md) · [Native books](purchases.json.gz) · [Reader](records.py) ·
[Clock bounds](CONVERSION.md) · [Detector proof](SPECTRUM.md)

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

At 40 charge $p$ per receipt and $q$ per advance of the mark above 121.
Test $(p,q)=(20,19)$ and $(79,77)$ separately. Use a constant conversion
of units within and across the three purchases. Origins are free.

* **At 23 include the carried mark.** Take the
  [relay rule](../../openRSI/thermal/shells/RELAY_MARK.md) at $\theta=1$.
  Since each issue to 40 occurs at cumulative issue count $3j-2$, removing
  subsequent issues in the same payout gives $V_j=R_j-4p/9$ in one choice
  of origins. The mark at 23 agrees with the clipped mark reaching 40.
  It is recoverable in the replay and by comparing the paired records.
  A local instrument needs access to it. Each return fits between its
  receipt and the next completion. Now $D=p/[3(p+q)]<0.18$.
* **At 23 price each signed entry by its peer and direction.** Allow
  six arbitrary positive prices common to the purchases. The denominator
  is one full repeat. The numerator includes twice the price of receiving
  the reply from 40. The [sharp lower bounds on that price](CONVERSION.md)
  imply $D>0.95$ on O at both priorities for either price at 40.
  The bounds on the price need not be sharp for $D$.

Time the three stops on a separate line and propagate its errors to $D$.
An interval wholly between 0.18 and 0.95 excludes both proposals under
these assumptions. Counting the assigned prices again cannot decide.
A change of calibration across preparations would require a new test.

## 2a · What a microscopic reader would need

Suppose a fixed passive instrument run autonomously from identical
preparations must give the payout size with certainty at each launch.
Under signed entry prices the [least numbers of occupied energies](SPECTRUM.md)
are **1027 in O, five in X and two in Y**. Under the relay rule, 54 suffice at the first price and 72 at the second. The constructions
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
