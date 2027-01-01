# Can a payment leaving the panel change U’s clock test?

**Level-indexed repair v0.1 · 2b.** The other journals reveal more
about the order of events. **The sharp clock limits survive.** On bounded Level 202,
mask 28, decreasing priority, U (65158) gains 170 comparisons with
earlier operations at other readers in the panel. Across A, B, C, U,
V, Y and Z there are **zero** new comparisons with both ends among
those seven readers. The check covers all four masks and the reversed
priority control.

| Mask | Receiving priority | New ordered pairs in the 85 books | Pairs ending at U |
|---|---|---:|---:|
| 19 | Decreasing | 66,981 | 184 |
| 22 | Decreasing | 68,786 | 182 |
| 25 | Decreasing | 66,503 | 178 |
| 28 | Decreasing | 68,310 | 170 |
| 28 | Increasing | 64,686 | 161 |

Each pair counts two signed journal entries whose order follows from the
additional books. Multiple paths between the same entries count once.

## What the extra records test

* With the [two timing proposals](OFFSETS.md), extend the flight floor
  of 0.0815δ to payments outside the panel too. The sharp upper limit
  on (U26 − U25)/(U25 − U24) remains **1603/3977 early and 1/1859 late**.
* With increasing priority and unrestricted positive flights, the two
  successive U gaps still admit both (0.1, 1.5) and (1.5, 0.1) in the
  control’s units.
* For the [common flight on internal payments](FLIGHT.md), allow
  unrestricted positive durations outside. The period ratio still ranges
  over (5/6, 17/14), and the [four fixed clock patterns](ALL_CONTACTS.md)
  keep their respective flight limits. Both [pointer alternatives](OPTICAL.md)
  keep their sharp ceilings of 11.5% and 1.5% of a B gap.

These are separate calibration tests. None imposes a repeating clock on
the exterior books. The records still lack an independent duration at U.

## How to check the whole exterior

Run `python -IB exterior.py` here with the reference engine’s NumPy and
C compiler. The [replay](exterior.py) settles each preparation at radii
54 and 58 with opposite traversal orders. It uses all signed entries
through the end of the [train prefix](../../CIRCUIT.md#replay). Each
half-service completes its deliveries before the next one begins.
Later entries can never be predecessors of these entries. This identifies
a complete cut of the payment order without treating service as elapsed
time.

Match each issue and receipt by sender, recipient and directed ordinal.
Every path through the exterior splits into excursions between an exit
and the next re-entry. Keep the largest number of payments for each
exit and re-entry pair. Under the flight floor, count from the receipt
preceding the exit. Each decreasing-priority trial gives 10,037 such
receipt pairs, with up to 36 payments in one excursion. For the internal
common flight, the preceding dated event can itself be an issue. In that
case use its matched receipt date minus the proposed flight.

These inequalities suffice. In a finite acyclic order, an undated entry
can follow all its predecessors by the required delays provided all
paths between already dated events have enough room. Give each strict
step a small positive slack, then assign the remaining dates by taking
successive maximum lower bounds. Initial entries can start sufficiently
early. The replay verifies 39 limiting and interior assignments with the
extra inequalities. Interpolation gives the same open bounds as before.
