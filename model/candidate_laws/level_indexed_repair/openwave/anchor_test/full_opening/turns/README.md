# Can the turn at 21 explain the longer echo?

**2a and 2b · OW-02/03.** A longer wait when 21 immediately pays 22 back explains the [two echoes at 22](../ECHO.md) in isolation. Two more comparisons make a fixed wait for that turn impossible, even allowing a separate wait for every possible turn at every station. One bit of local clock history suffices to fit these examples again.

[Exact check](check.py) · [Original purchases](../books.json.gz) · [Scan books](../scan.json.gz)

## What the clocks would have to agree on

Use [level-indexed repair v0.1 on the occupied Level 0 opening 5007](../README.md). Each grant clears separately. Follow each issue to its signed receipt. A **turn** $(a,b,c)$ means that $b$ receives from $a$ and next pays $c$. Assign a strictly positive duration $t(a,b,c)$ from that receipt at $b$ to the receipt at $c$. It includes any handling at $b$ and the flight to $c$. Each ordered triple has its own price, shared across trials. No reciprocity, equal hop lengths or global clock is assumed.

Ask whether these durations fit clocks that assign the **same ratio of two successive gaps** to the same local record through the comparison. Each clock may use its entire earlier compact word, including issued and received directions, payload masks, local grant history and the clearance cuts. Even a separate overall scale per trial cancels. The observers are given no remote grant labels or extra timing data.

Each row below compares two copies. The named observer has identical compact records through all three indicated credits. One of the two gaps follows exactly the same sequence of turns, hence has the same positive duration. The other gap must then have equal duration too. Count the turn starting at the first credit and stop on receipt of the last one.

| Observer and credits | Left and right trials | First gap, hops | Second gap, hops |
|---|---|---:|---:|
| 22, 78–80 | Probe 18 after 25 then 21 versus 25 then 32 | 4 / 4 | 2 / 14 |
| 12, 92–94 | First grant at 1 versus 10 | 2 / 2 | 8 / 10 |
| 23, 87–89 | Eleventh grant of the [scan at 0](../SCAN.md) after 25 then 13 versus 25 then 18 | 8 / 20 | 4 / 4 |
| 12, 92–94 | First grant at 13 versus 26 | 8 / 8, different routes | 2 / 2 |
| 4, 99–101 | First grant at 6 versus 22 | 12 / 24 | 4 / 4 |

The two rows for 12 use different incoming words. At 23 only the prefix through that scan grant is compared. Later entries can distinguish the trials.

## What the turnaround at 21 would have to cost

Write $A=t(22,21,22)$ for the disputed turnaround, $B=t(11,14,29)$ and $C=t(14,13,14)+t(13,14,29)$. Cancel matching turns in each test gap.

* At 12 on grants 1 and 10, the second echo must give $B=t(11,14,13)+C$, so $B>C$.
* At 23, the shorter first echo has just $C$ left after cancellation. The longer one still includes $A$, $B$ and twelve other positive terms. Thus $C>B+A$.

This would force $A<0$. At 22 itself, equality of the second echoes requires $A$ to equal thirteen positive terms. Adding the three right-minus-left differences leaves **26 positive terms and no negative ones**. If each turn costs at least $d$, at least one test gap must disagree by $26d/3$ or more in the common duration units.

There is also an exclusion using only the original purchase archive. Add the right-minus-left turn counts of the first gaps in the last two rows. Every negative coefficient cancels and twelve positive terms remain. Both checks pass on both intake priorities. No duration is inferred from the order of visits.

## A local alternative

Allow the relay to distinguish **even from odd receipt numbers** on its own clock just after receiving. Give every turn one unit, then add these waits.

| Turn | Even | Odd |
|---|---:|---:|
| 22 → 21 → 22 | 12 | 0 |
| 13 → 2 → 13 | 0 | 10 |
| 11 → 14 → 29 | 2 | 0 |
| 14 → 13 → 14 | 14 | 0 |
| 3 → 6 → 9 | 12 | 0 |

Both trials of each row now give the same pair of durations. In table order they are (14, 14), (2, 10), (22, 4), (8, 2) and (24, 4). For example, 21 receives from 22 on its own credit 80 in the short probe echo and credit 87 in the longer scan echo at 23. It waits only on the first of these two occasions. Price and directed routes remain as recorded.

Run `python3 -IBS check.py` here. This retrospective test uses existing paid records. It excludes one timing assumption jointly with the stated clock transfer. The parity waits were selected to fit these five comparisons. Other traces, independent timing measurements and richer messages can test the fit. A physical duration, a conversion to energy and a final repair law remain open.
