# One grant lets a third reader compare two signals

**2a · OW-03 and OW-30 · Retrospective.** The two U readers can each
report the same distribution of entire unmodified histories under two
preparations. A different observer can tell the preparations apart by
counting payments in one intake after a fixed intervention. The following
two comparisons hold different things fixed.

[Accounts](../README.md) · [Signed copies](../accounts.json.gz) ·
[Two other purchases](../ten/README.md) · [Checker](read.py)

Use the centre's first primary receipt. On a fresh copy give **one grant
to the right B only** and let ordinary service continue. Neither detector
gets a command. Count incoming groups separated by the detector's own
issues, starting after launch. Check the number of outgoing payments in
the following group too. It equals the reported count in every case below.

| Mounting | U pair | Right B | First detector | Second detector |
|---|---|---|---|---|
| Bounded Level 202 | 65180, 64128 | 65158 | 65163 | 65176 |
| Complete Level 5 | 2034, 2018 | 2046 | 1993 | 2036 |

Each column below uses equal numbers of two launch triples. The weights
are chosen. The letters give left, centre and right preparations. A dash
means no launch, f and o start at opposite positions, and b uses both.

| Test | Two matching signals | Two different signals | Named local intake | Counts in the listed order |
|---|---|---|---|---|
| Same bills | `-bb`, `fff` | `-bf`, `ffb` | First detector, fifth | 1, 1 versus 2, 2 |
| Same period | `off`, `foo` | `ffo`, `oof` | Second detector, second | 2, 2 versus 1, 1 |

## Which records already give away the answer?

In each comparison, **each U separately** has the same pair of free
books through settlement in the two columns. This includes its own
launch tickets, opening balance and door, and every subsequent entry.
All 52 stations pass this individual comparison through the ten-mark
window. Extending it through settlement to all 52 fails for the first
test. Pooling the two free U books distinguishes both tests. The table
asks whether one observer can read the relation locally.

**Same bills.** The free words are `1010101010` and `0110011001`, one of
each per U per column. This compares different rhythms. Every triple
costs T = 66 and W = 8 on the [two jobs](../ten/README.md). On another
copy ask each U and its V witness to finish six payments from the cut.
The four bills are (2,2,2,2) without intervention and (2,2,2,1) after it.

* Without intervention, even the number of commands in the purchase log
  reveals the column. It is 32 or 34 versus 33. Different numbers of
  payments were already complete when the buyer took over.
* With the right grant, the four U and V books jointly through the ten
  marks, the complete purchase transcript on its copy and the separate
  long and short prices at both appointments have the same distribution
  across columns. The command counts are 30, 31 versus 30, 31. Supplying
  the total launch ticket count alongside them would leak the answer
  (8, 6 versus 6, 8). The detector receives neither.
* The first detector reports 2, 1 versus 2, 1 without a grant. With the
  left grant alone or both grants it reports one throughout.

**Same period.** The free words start `0110` and `1001` and repeat.
They agree in the first column and are complementary in the second.
Every triple uses six launch tickets, T = 67 and W = 9. The separate
six-payment prices per arm match in distribution. Their unfunded sum
already distinguishes 6 or 8 from 7. The second detector loses its
contrast with no grant or the left grant alone. With both grants its
counts still distinguish the columns.

## How far does the comparison transfer?

Repeat at the sixth appointment on the patch and the fourth on Level 5,
the only later cuts in this archive. Use the fourth new intake at the
first detector and the first new intake at the second. These are local
intakes numbered $2k+3$ and $3k/2+e$ respectively at these later cuts,
where $e$ counts the second detector's own launch tickets.

* The same-period result survives. The one-grant count is two for
  matching signals and one for opposite signals on all 128 comparisons
  with f or o at both U readers, including either cut, both scans and
  any left launch.
* Keeping the same-bills triples unchanged loses both the common price
  and the distinction (1, 2 versus 1, 2). Replacing each f with o restores
  both. The funded purchase logs still match but pooling them with the
  four histories and other prices now distinguishes the columns.
* On all 512 appointments let $z$ be the centre's companion bit at the
  cut and $a,b$ the next intervening companion bits at the two U readers
  on the **free** copy. At the first detector's fourth new intake after
  the right grant, 65166 pays if either bit is one. 65178 pays except
  when both are one and $z=0$. Their counterparts are 1998 and 2032.
  This accounts for every payment there. At $z=0$ the count is one plus
  the exclusive OR. At $z=1$ two ones also give two payments.

Run `python3 -IBS read.py` here. Both scans are included as checks.
These are measured responses to a local intervention on selected
preparations. Ordinary communication can carry the comparison. The
results establish neither quantum coherence nor a work to energy conversion.
