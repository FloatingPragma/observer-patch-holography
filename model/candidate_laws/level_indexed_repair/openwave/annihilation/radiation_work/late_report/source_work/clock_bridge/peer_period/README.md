# Whose clock do two successive payments measure?

**On a free release, 13 can use two consecutive payments from 26’s same door to infer that three receipts reached 26. On its own clock, 13 may count just one.** This distinction survives changes of opening on the bounded Level 202 apparatus. A second experiment admits extra work at 26. Observer 13 then receives exactly the same two tickets while 26 counts one, two or three receipts. Pooling the sender’s dates with two work measurements tells the observers how many extra units entered between tickets. [Protocol and held comparisons](PLAN.md) · [Bilateral records of the interventions](assay-books.json.gz)

## Predicting a clock reading on a freely released grant

Each working station has a resident unit. After one extra unit is released at 47, a station must receive it to be able to make its next payment. Each payment leaves the resident behind. Take two successive issues from one door of 13 or 26 during this release. Immediately after each issue the sender has one resident. Its doors cycle, so exactly three payments, counting the last and excluding the first, occur between these cuts. Without extra funding, its stock ledger therefore requires **three incoming receipts at the sender**. The recipient can read the door and its consecutive ordinals from its own two receipts. It needs no simultaneity convention, guess about the tour length, or independent physical clock scale for this prediction. [Finite implication](PeerPeriod.lean) · [Repair and ticket definition](../../../../../../../RULE.md)

On grant 36 of opening 1503/11 the recipients also happened to read three local ticks per period, in both directions. We tested this second prediction on later grants, other placements and other openings. The table counts consecutive pairs on the same door within one free release. Each entry gives counts for **one / two / three ticks on the recipient’s clock**. All 1,384 pairs were three ticks apart at the sender. These are exact counts on a finite menu of archived experiments. Placements and successive releases share preparation history.

| Enrolled releases | Arrivals at 13 from 26 | Arrivals at 26 from 13 |
| --- | ---: | ---: |
| Grant 36 on 1503/11 | 0 / 0 / 2 | 0 / 0 / 2 |
| The next 28 grants, same placement | 2 / 1 / 1 | 0 / 0 / 1 |
| All 960 grants at the other 15 placements, same opening | 33 / 17 / 131 | 0 / 0 / 104 |
| All 4,096 grants on four other openings | 74 / 120 / 489 | 0 / 4 / 403 |

A grant with fewer than two qualifying arrivals yields no interval. For instance, only four of the 28 later grants produced an interval at 13, and only one did at 26. The machine-readable results include all misses. Even the apparent regularity at 26 on opening 1503 fails elsewhere. On 1501/14 grant 7, 13 issued on credits 1921 and 1924 while 26 received on 1900 and 1902. [Counts, exposures and first exceptions](periods.json) · [Recompute from the original free-release books](read.py)

Two additional observers can bound when the original grant-36 contacts occurred. In causal order the three receipts from 26 at 13 each lie between independently identifiable pairs of receipts at 47, respectively 1902–1903, 1905–1906 and 1908–1909. The three reverse arrivals lie in the same respective brackets. The brackets at 0 are wider, respectively 1928–1932, 1930–1932 and 1933–1934. These bounds follow shared tickets and local entries, including earlier grants where the causal chain reaches them. The calculation gives no causal precedence simply for an earlier funding instruction. Both reference stations also received the moving work. Neither supplies an independently established physical oscillation in these data. The [crossed-clock comparison](../crossed_clocks/README.md) gives two stationary reconstructions of the original free flight in which the same receipts have different periods.

## How many extra units reached 26?

On grant 41 of 1503/11, observer 13 receives the consecutive tickets **(26, door 2, 660)** and **(26, door 2, 661)** on its own credits **1982 and 1983**. It pays 26 once between them. In ordinary repair 26 also receives later returns from 45 and 47 before it can pay the second ticket. On copies of the preparation we withheld one or both of those returns and varied the work available at 26. After the first and after the second issue, a matched assay at 26 adds one pilot unit and offers four task opportunities. If it issues fewer than four, the issue count equals the original stock. Observer 45 supplies the closing receipt after the offers. At 13 a separately funded receipt from 24 closes the window even when the second ticket is missing.

| Preparation | Second ticket at 13 | Stock at 26, opening → closing | Receipts at 26 | Extra grants inferred inside the window |
| --- | ---: | ---: | ---: | ---: |
| Ordinary return | Yes | 1 → 1 | 3 | 0 |
| Hold last return, supply one unit | Yes | 1 → 1 | 2 | 1 |
| Hold last two returns, supply two units | Yes | 1 → 1 | 1 | 2 |
| Hold last two returns, supply two units before the first issue | Yes | 3 → 1 | 1 | 0 |
| Hold last two returns, supply one unit | No | 1 → 1 | 1 | 1 |

Across the four successful trials, 13’s complete **3,968 compact entries** agree through the second ticket. With 13 as the selected reporter, it sends its date onward through 4, 1, 2, 9, 18 and 7 to 0 along a separately funded route. Observer 0 receives **13’s date 1983 on its own credit 1937** in all four cases. The sender’s notebook resolves three different elapsed counts. The opening stock assay then distinguishes two fresh grants from drawing on two units already present. For a completed turn the exact account is grants = 3 − sender receipts + closing stock − opening stock. The last trial paid only two tasks, and the assay correctly gives one grant using that measured issue count. [Acquisition and independent book checks](assay.py) · [Finite balance proof](PeerPeriod.lean)

**Microscopic and gravity scope (2a, 2b).** The consecutive tickets give a remote receipt clock on a freely moving excess. Local receipts and work measurements expose supplies that change that clock comparison. OW-02 and OW-03 still need an independently identified resting excitation with an energy measurement and a recurring phase on a physically calibrated clock. OW-26 still needs a physical range and source comparison. None of the clock arithmetic assigns a second, a mass or a distance to a credit.

Run `python3 -IBS read.py` for the held-clock census and `python3 -IBS assay.py` for the funding controls. In the repair environment, `python3 -IB assay.py --acquire` repeats the five preparations from settlement and compares the resulting books with the archive.
