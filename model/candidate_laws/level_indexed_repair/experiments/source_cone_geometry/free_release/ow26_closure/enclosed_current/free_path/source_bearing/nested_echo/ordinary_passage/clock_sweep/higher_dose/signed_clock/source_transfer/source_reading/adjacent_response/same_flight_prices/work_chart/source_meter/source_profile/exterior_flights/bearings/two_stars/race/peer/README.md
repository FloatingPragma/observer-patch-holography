# Two identical journals require opposite receipt orders

**2b · bounded Level 202, seed 1477 · OW-26 and OW-27.** Observer 7
records payment 101 from 0. Observer 18 records payment 60 from 35.
In one preparation the payment to 7 is in the causal past of the one
to 18. In another the order reverses. **Both readers have identical
ordinary journals through their respective payments across the two
copies.** Registering them as peers lets each tell the difference at
that very receipt.

[Discovery](PLAN.md) · [Archive](books.json.gz) · [Reader](read.py) · [Acquisition](acquire.py)

## What was held fixed

Start from [opening B](../SINGLE.md) before the alternating train.
Give one unit to each named donor in order, clearing the payments
after each unit. Neither reader receives a new grant. Write $X_i$ for
7's receipt $i$ and $Y_j$ for 18's receipt $j$.

| Donors | Ticket order | Latest 18 credit reported at $X_{101}$ | Latest 7 credit reported at $Y_{60}$ |
|---|---|---:|---:|
| 9, 9, 0 | $X_{101}\to Y_{60}$ | 58 | 101 |
| 20, 9, 33, 0 | $Y_{60}\to X_{101}$ | 60 | 99 |

At 7 the common opening has 194 entries. The next seven symbols
`5142303` end at entry 201. At 18 the first 111 entries are followed
by `415240315` through entry 120. We compare the full ordinary journals
from the opening, including contact numbers and clock readings.

Track payments by sender, recipient and ordinal. Local book order links
each receipt to a later issue. These paths witness the two arrows.

* First copy follows 7 → 16 → 33 → 52 → 35 → 18.
* Second copy follows 18 → 9 → 20 → 37 → 56 → 35 → 52 → 33 → 16 → 29 → 14 → 5 → 0 → 7.

## What the extra reading buys

Suppose each observer applies a fixed rule to its own ordinary prefix,
with origins and comparison of units fixed across preparations. However
much memory it uses, each observer must get the same date in both
copies. Strict respect for the two arrows would require each of those
dates to precede the other. This rules out that local prescription.
The two preparations are different experiments.

Register 18 and 7 as peers on copies. The payments and grants stay
unchanged. At each observer the registered journals agree across
preparations until the target receipt. There the only new distinguishing
field is `latestForeignCredit`. A report of 101 at 18 certifies receipt
101 at 7 in its past. A report of 60 at 7 certifies the reverse order
in the second copy. Either threshold distinguishes these two trials.
In general a low report alone leaves the reverse order and incomparability
to be distinguished. The reports settle order here. They give no elapsed
duration, distance or gravitational response.

Run `python3 -IBS read.py` for all directed tickets, the full prefixes
and the report comparison. With simulator dependencies,
`python3 -IB acquire.py` reproduces the archive in both traversal orders.

## How far the earlier clock fit transfers

A separate retrospective test applies the [published prices and conversion](../TRANSFER_ORDER.md)
to 44 shorter runs in the [first archive](../README.md), the
[third payments](../THIRD.md) and the [substitutions](../substitute.json.gz).
They give 9,995 comparisons, with repeated prefixes and 25 distinct pairs
of payment strings at the readers. The frozen conversion fails on 32 runs.
After the earlier offset of −1/16 it still fails on 29.

Consider the two grants at 33 or 52 after twenty pairs, followed by
the same purchases at 7 and 20. The first gives $X_{141}\to Y_{104}$,
the second $Y_{105}\to X_{141}$. The 302 symbols through $X_{141}$
agree. The prices at the two ends are identical across the two trials,
810 and 630 on each A opening, 808 and 629 on B. No fixed increasing
conversions can rescue **these prices**. A rule using only receipt
number at 18 and the same ordinary prefix at 7 also fails, since
$Y_{104}$ must precede $Y_{105}$ on that scale. Other price tables
on those 44 runs are a separate question. Run `python3 -IBS short.py`.

The fresh trials above give a stronger exclusion for ordinary journals.
[Comparing peer reports](../registered/README.md) supplies the missing
order and predicts a return on a specified contact.

## One replacement on the 49 earlier runs

The observer-time team supplied a different price table. At 7 it
uses the current symbol and one predecessor. At 18 it uses only the
current symbol, including which door paid. [The reader](short.py)
checks it on the 44 shorter runs, three trains through pair 302 and
two single grants. It fits **15,662** comparisons on 29 different pairs
of payment strings across the 49 runs. There was no blind test.

To see why an increasing conversion exists, write $x,y$ for the two
integer totals. Let $L(x)$ be the largest $y$ required to precede a
total at 7 no greater than $x$, or zero if none. Convert $x$ to
$L(x)+x/(x+1)$, keeping $y$ unchanged. The first term never decreases
and the fraction increases strictly below one. The reader checks that
every required upper bound is at least $L(x)+1$. This one comparison
rule suffices on those histories. The [earlier lower bound](../TRANSFER_ORDER.md)
rules out removing the predecessor at both readers. On the two new
trials at the top of this page even the full ordinary prefixes fail.
