# Three local clocks and a factor of two

**2a and 2b · OW-27.** On the same [paid probe](RECEIVER_843.md), 1122 and 1608 each record an interval surrounding one recorded by 1229. On the other preparation 1229 surrounds both, one after the other. The local entries match at each observer, even including seven earlier postings.

If these three intervals repeat their durations, **at least one clock rate relative to 1229 must more than double**. Conversely, if the rates barely change, the relative durations must change substantially. No numerical date for the grant, transit time per payment or common starting signal enters this test. The records alone do not establish a physical doubling.

[Local records](brackets.json.gz) · [Acquisition](acquire_brackets.py) · [Exact replay and clock tables](brackets.py) · [Full paying chains](receiver_843.json.gz)

## What three observers can compare

On the bounded Level 202 opening 1477 use one reserved unit per worker, placement zero. X receives 8,192 extra units at 732 and Y at 2124. Clear and then buy 23 single pulses at 843 with clearance after each. Use only pulse 23 for the timing comparison. This is a retrospective selection on the archived chains. A fresh acquisition checked all 46 chains and read the local signs under both priorities and both traversals. Each sign includes the direction, the contact and the five-label mask. The retained pair pages stayed fixed through this pulse. The two preparations can differ in their earlier histories and absolute local receipt numbers.

The table identifies intervals by two receipts on the unique chain. Transfer numbers mark order only. Read down each column on the respective copy.

| Observer | X | Y |
|---|---:|---:|
| A, 1122 | 201–211 | 181–183 |
| C, 1608 | 33–285 | 133–139 |
| B, 1229 | 206–208 | 120–186 |

For a stationary comparison write $\rho_{iP}$ for the rate of i relative to B on preparation P. For example, a local duration $a_X$ at A takes $a_X/\rho_{AX}$ in B units. Let $a_P,c_P,b_P$ be the three durations above. An affine comparison may use arbitrary origins and positive rates on each copy. Only strict causal ordering and this comparison are needed.

* In X both A and C surround B. Thus $a_X/\rho_{AX}>b_X$ and $c_X/\rho_{CX}>b_X$.
* In Y both C and A lie inside B and are disjoint. Thus $b_Y>c_Y/\rho_{CY}+a_Y/\rho_{AY}$.

Put $d_A=a_Y/a_X$ and likewise for B and C. Write $g_i=\rho_{iY}/\rho_{iX}$. Elimination gives the measured constraint

$$
 d_B > d_A/g_A+d_C/g_C .
$$

For example, if neither relative rate increases by more than 1%, the largest duration ratio divided by the smallest exceeds $200/101$. If the three intervals repeat their durations, both relative rates increase and at least one increases by a factor greater than two. This remains true if the three durations all scale by the same factor.

## Why seven earlier entries matter

Test a clock assigning a positive local duration to the gap from one receipt to the next. It can depend arbitrarily on the station, the complete signed word from receipt through next receipt and the preceding m signed entries. Use one table across the two preparations. An observer's rate relative to another can still change. The timing comparison is only between the three observers. Other postings can have any positive gaps consistent with the chain.

* **Up to three earlier entries.** No stationary comparison fits. At A compare the four receipts (11, 77, 201, 211) in X with (47, 149, 181, 183) in Y. At B use (8, 204, 206, 208) and (50, 118, 120, 186). Each station has the same seven local postings and the same three preceding entries in its two blocks. Use A's first and last gaps and B's first gap and last two gaps together. In X the first B gap contains the first A gap, while the last A gap contains the last two B gaps. Hence the early to late ratio is larger at B. Both containments reverse in Y. No fixed pair of local ratios works.
* **Four through seven.** All three durations in the table repeat, so the factor of two is necessary. It is a sharp infimum on the complete two orders. For every integer $n\ge57$ the replay gives one table using four earlier entries with $g_A=g_C=2+14/n$. It therefore works also with more memory by ignoring extra entries. It assigns each distinct local word a single positive duration. Converting to the comparison units, every gap between adjacent observed receipts has form $p n+q+r/n$ with $p,q\ge0$, at least one of p and q at least one, and $r\ge-56$. The replay checks these coefficients exactly by quadratic interpolation after multiplication by n.
* **Eight earlier entries.** The extra sign at B differs. A table on 22 distinct local words now fits the full orders even with the same rates. The replay checks strict separation if each observer's conversion on each copy varies independently by up to 1%. Either direction of a small rate change is possible. The table demonstrates feasibility and was selected on these records. Its physical interpretation is open.

## A challenge to the weak clock proposal

For C relative to B the [harmonic proposal](HARMONIC.md) gives $\rho_C=1+\eta(\Psi_B-\Psi_C)+O(\eta^2)$ with the same positive strength. At donor clearance the coefficient is 208.134 on X and −60.857 on Y, rounded. Even counting every later probe up to any prefix changes the coefficient by at most $4N/3$, where N is the maximum increase in issue count. This follows from the [positive averaging bound](RECEIVER_843.md#does-the-extra-funding-reverse-the-harmonic-prediction). The maxima are 81 and 94. The coefficient on X therefore exceeds the one on Y by more than 35 throughout. For sufficiently small coupling and a stationary interpretation this predicts $g_C<1$.

That prediction cannot accompany the short local clock tables above. The longer table permits it. This leaves a concrete calibration question for the same observers. Does the earlier differing sign at B change the measured gap, or does an independent physical standard show that the gap repeats? Reading the duration from the chosen table would assume the answer. The test does not identify the paid chain as light or its turns as gravitational bending.

Run **python3 -IBS brackets.py** here. In the simulator environment **python -B acquire_brackets.py** repeats the local comparison.
