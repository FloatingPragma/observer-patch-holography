# When can S tell which way C paid?

**2a and 2b · Level-indexed repair v0.1.** On three complete small spheres and one bounded Level 202 patch, a receiver S can read a change two contacts away through the dates carried by its neighbour B. When everyone starts with four units, the first two groups of replies at S agree in every comparison. The first incomplete turn at C tells the readers where to look later. On a fresh set of 48 pairs the rule predicted **35 dates one credit earlier and 13 missing payments**. These are B's own receipt numbers on direct payments to S. Physical elapsed time and the final law remain open.

## What changes and what stays fixed

Use the native openings of [the law](../../../../../../README.md), placement 1, all ordinary contacts, source labels and collectors. On Levels 1, 2 and 3 and the supplied 202 patch, use compact register 0 and separately 1 as S. Use each of its three neighbours B and each of B's two neighbours C other than S. These six C are distinct working stations. No other neighbour of S can pay the same C. The [archive](returns.json.gz) gives all three addresses, ordered doors and receiving priorities. S is at triangle 0 on the complete spheres.

Point B first to C. In the reference opening point C first to B. In the other opening advance only C's initial door by one. Keep all other initial hands at seed 1477. Run both priorities. Use the same registration of S and B throughout a pair. Match the first payment from B to S with the first receipt there from B and so on. The latest B mark on each such receipt equals B's receipt total when it paid. No earlier route can bring a later B date. The [reader](check_echo.py) independently verifies the two directions of this correspondence on every book.

Each comparison represents a choice between these two preparations after calibration. Other causes of an absent payment remain possible. The registration supplies access to a neighbour's marks. The observer never reads the changed initial door.

## A quiet opening gives an immediate answer

Give every working register one resident and S nine extra units. In S's own book look between payments six and seven for a receipt from B. If present, read its B mark.

| C's first door | Condition | Prediction | Matches |
|---|---|---|---:|
| Back to B | Either order | 3 | 96 |
| Turned away | S follows C in B's cycle | 2 | 48 |
| Turned away | S precedes C in B's cycle | Absent | 48 |

S pays all neighbours once in its first three payments. B spends its one new unit on C. At C the only possible first payment in this exchange came from B. When C pays back, B takes that payment together with S's second. That puts B at three receipts. Its two issues now include S in either cyclic order. When C turns away, B has only S's second payment to spend. Its next door decides whether S hears from B. This argument allows arbitrary initial doors at the other stations, subject to the stated contacts and quiet preparation.

## Which local contact pattern is enough?

The place of the receipt matters. Later in the book B can reach three credits by another route. Even in the selected window S learns which way C paid only because B was aimed at C. A return from B's other neighbour could give the same reading if B began there instead.

There is a sharp local condition for this two-preparation comparison. Assume simple reciprocal working contacts in two alternating lanes with three doors each. An unused door may drain. Call B's third neighbour X. Look at S's other working neighbours. **None may touch X and at most one may touch C.** This is necessary and sufficient for the table to hold for every choice of the other initial doors when the change at C advances by one.

Each other neighbour of S gets one unit and pays one. Let $i$ and $j$ count their payments to C and X respectively. C has $1+i$ units to spend and X has $j$. When C advances one door past B, it reaches B again only on its third issue. Thus $i\le1$ and $j=0$ suffice. If two others can pay C, both can do so and make the turned C pay B. If one can pay X, X can pay B while C pays B too, giving mark 4. Both failures use the same service rule. If C can advance **two** doors as well, even one other contact to C can cause a false return on C's second issue. For that larger comparison the exact condition is absence of any four-cycle through the S to B contact.

The [local enumeration](corners.py) checks all sixteen choices of available contacts for S's two other neighbours. This is a calculation on the rule. The sphere measurements above use the stricter pattern in both preparations. No clock duration is assigned to a service.

## Four units at every working station

Now remove the nine extra units and start everyone with four units. This time both versions of C pay all three doors at first. The ordinary words and registered marks of S through the intake after six issues agree for all 96 pairs. Both read 6 from B. Applying the quiet rule to this record would give no valid answer.

The two versions of C keep paying the same neighbours while C pays complete triples or nothing. Within a triple the three door numbers on C's book change order. The recipients get the same payments, labels and dates. The first visit with just one or two payments sends to B only in the reference. The following test uses that fact without giving S access to a service index.

1. In the reference book of C, group consecutive payments. Find the first group whose length leaves a remainder on division by three. Count all complete triples up to the remainder, including those within that group. Call the count $j$. A partial payment group spends all available excess. Another such issue must wait for a receipt, so the first short turn cannot be hidden inside a later complete triple.
2. On the reference book of B locate receipt $j+1$ from C. Take its entire uninterrupted intake. Let $t$ count all B receipts through this intake, $p$ its earlier issues and $k$ one more than its earlier payments to S. Before the next issue B can spend $3+t-p$ units. The changed intake has one fewer. No other sender to B could already have reacted to C's first changed payment.
3. At B, start at the next door after $p$ payments. Read up to three successive doors under each budget. If both include S, predict B mark $t$ on S's $k$th receipt from B under the reference and $t-1$ after the change. The number of earlier issues at S stays fixed. If only the reference includes S, use that reference receipt to record **how many payments S had already made**. Predict no receipt from B at that local count in the altered opening, provided another payer shares this intake at S.

The last condition matters. The other payer cannot have heard from C on this exchange because the six second neighbours are distinct. Its payment ensures S advances before any later B receipt could imitate the missing one. In all 37 applications the reference intake has that witness. If neither budget pays S, the rule gives no direct forecast here.

| Comparison | Date decreases by one | Payment missing at that count | No forecast |
|---|---:|---:|---:|
| Level 1 | 20 | 2 | 2 |
| Level 2 | 16 | 8 | 0 |
| Level 3 | 16 | 8 | 0 |
| Bounded 202 | 18 | 6 | 0 |
| Fresh seed, all four layouts | 35 | 13 | 0 |

We tested the early answers first. The 70 date predictions used later books with the same whole-tape digests. The 24 missing replies suggested the extra condition on the intake at S. We then fixed both tests and changed the other hands to seed 74831 with ordinary priority for [48 further comparisons](transfer.json.gz). Every issued prediction passed. The two abstentions concern the same route at opposite priorities on Level 1, from 1 through 8 to 15. The complete S records do differ there. The rule does not predict that later difference. The priority repeats and the alternative traversals serve as controls, so the table gives no estimate of a population success probability.

## Replay

Run **python -IBS check_echo.py** here. Each compressed JSON row gives the level, priority reversal, initial stock setting, S, B and C, the local chart and both runs. The words are hex bytes including labels. The S and B arrays also store differences of successive foreign marks starting at zero. Each run includes the event count and SHA-256 of the entire settled tape under the registration. The SHA-256 checks on the uncompressed archives are in the reader.

Run **python -IB echo.py** with the native dependencies. The [acquisition](echo.py) reorders whole registers for monitoring, checks physical addresses and compares both service traversals through settlement. The [path experiment](README.md) studies what these kinds of dates can resolve when a buyer keeps paying. None of the three readings, a date, an absence or an unchanged initial word, identifies a particle or separates flight time from local processing.
