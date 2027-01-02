# Two pulse trains test the clocks that count them

**2a and 2b · OW-27 · bounded Level 202 opening 1486.** Observers 21 and 38 send to each other every third receipt. Neither receives a grant. Other observers can predict the strongest frequency in each incoming train when 3 and 10 repeat a short pattern of purchases. Group the same purchases by buyer and the count still works, but the frequency often changes.

**Can the meter recover both amounts?** [One fixed test](SINGLE.md) after a known launch gave exact answers at either receiver on [64 native comparisons](PROBES.md). [Observers 8 and 23](PAIR.md) can use a shorter test together. On the first test [one more payer at 38](FACTS.md) resolves an ambiguity in separate predictions for the pair.

**How many purchases can the meter miss?** The [sharp admission bounds](ADMISSIONS.md) are seven units from launch, fourteen on an arbitrary interval with three possible earlier reports and fifteen with a binary report. Even the complete signed interval can be identical with thirty extra purchases.

## What did the receivers hear?

The [plan](PLAN.md) fixed the links, tests, controls and threshold before the mixed runs. Each observer marks a one on receiving from the other and a zero on every other receipt. The numbers below are cycles per receiver receipt. Each entry gives the strongest Fourier bin divided by the length of that book.

| Repeated block | Receipts at 19 and 40 | 21 to 38 | 38 to 21 |
|---|---|---|---|
| 3,10,10,10,10 | 120 and 192 | 69/261 | 87/207 |
| 3,10 | 156 and 156 | 78/234 | 78/234 |
| 10,3,3,3,3 | 192 and 120 | 87/207 | 69/261 |

Call the counts at 19, 40, 21 and 38 respectively $A,B,C,D$. After 1,040 single purchases, every worker returns to its starting door and holds its starting balance. One payment per full turn at 8 reaches 19 and one reaches 21. The same holds at 23 for 40 and 38. Thus $3C=3A+D$ and $3D=3B+C$. The two outer reports predict $C=(9A+3B)/8$ and $D=(3A+9B)/8$, hence $C/3$ pulses among $D$ receipts and $D/3$ among $C$. This [balance](../RATE_TRANSFER.md) explains every count. The order of receipt matters for the peak.

* **Short blocks.** The predicted bin won 24 of 24 comparisons with normalized height above 0.5597 and a lead above 0.1793. Relative to one pulse per three sender receipts the ratios are 23/29 and 29/23 for unequal funding. Only the balanced block gives an exactly three-receipt period. The other words first repeat after 207 or 261 receipts.
* **Grouped control.** Only 6 of 24 passed. Bins 59 and 102 displaced 69 and 87 in every unequal case. Even at equal funding, command 1 from 38 to 21 gave bin 53 over 78 on both priorities.
* **Counting tests.** Three programs, two commands, two directions and two priorities give 24 comparisons per schedule. Priorities repeat the readings. Both worker traversals agree. These are deterministic checks.

## Can two uniform clocks account for the shift?

A further check after acquisition uses four direct payments. Write $u[n]$ for receipt $n$ at observer $u$. In the first block of the table, command 0 gives

$$
21[203] \prec 38[256] \prec 38[258] \prec 21[204],
\qquad
38[54] \prec 21[42] \prec 21[44] \prec 38[55].
$$

At each change of observer the earlier receipt funds an actual dispatch to the later one. Only one unit is in service at a time. Match by rank on each directed contact. Even allowing arbitrary positive delivery and processing times, a single gap at each observer contains two gaps of the other. Write $a,A'$ for the shortest and longest gaps at 21 and $b,B'$ for those at 38 in any common duration comparison respecting strict order. Then $A'>2b$ and $B'>2a$. **At least one observer's longest gap exceeds twice its shortest.** This holds in all unequal runs and all grouped controls. In the regular balanced case one gap encloses one and in reverse two enclose two, still excluding two uniform clocks under strict order. With ties the inequalities become weak.

There is also a one-way test. In each unequal short-block run, take the sender with 261 receipts. Two successive pulses arrive one receiver gap apart. Elsewhere pulses two periods apart arrive six gaps apart. With sender gaps in $[s,S]$, receiver gaps in $[r,R]$ and spread $w$ of dispatch-to-receipt delays, strict order implies

$$
w>2s-R,\qquad w>6r-7S.
$$

The first emission interval contains two full sender gaps. The second fits inside seven, since each issue sits strictly between two receipts. Thus even examining this direction alone, uniform gaps would require $w>5r/9$ by adding seven times the first bound to twice the second. The two-way test already excludes that joint uniformity.

These bounds need no shared clock origin. The receivers could have variable pacing on a flat network with equal flights. The serial protocol permits one fixed duration per delivery and positive local waits. This leaves proper time, source mass and gravitational redshift open.

## Reproduce

Run `python3 -IBS headline.py` here to verify the [records](records.json.gz) using the [independent reader](headline.py). It bounds the cosine error in the autocorrelation sum before ranking all nonconstant bins through Nyquist. Use the repository environment with `python -B acquire.py` here to compare both native traversals to the archive. The [preparation](PREREG.json) fixes the programs.
