# Can the same clock span all 23 probes?

**2a and 2b · OW-27.** On the [843 experiment](RECEIVER_843.md), A is 381 and B is 2013. Both proposed clock orderings still fit when each new probe may start a fresh comparison. Requiring a single stationary comparison **across the intervening waits** changes the answer. On one preparation alone two gaps with matching local words must have different durations under a short memory hypothesis. One additional equality at A then selects a rate ordering opposite to the [harmonic proposal](RECEIVER_843.md#does-the-extra-funding-reverse-the-harmonic-prediction) for a specific range of memories.

[Signed postings](intervening.json.gz) · [Full paths](receiver_843.json.gz) · [Exact replay](intervening.py) · [Native acquisition](acquire_intervening.py)

Use the bounded Level 202 opening 1477, placement zero, one reserved unit per worker. Admit 8,192 at 732 on X and at 2124 on Y. After clearance, buy 23 single units at 843, clearing after each. Match payments on the unique chain of each unit. Write **8/252** for the receipt at transfer 252 of pulse 8. These numbers order events. No duration is assigned to a payment or to the laboratory wait between grants.

## Which intervals count?

The native acquisition checks both priorities and both traversal orders. X gives 26 receipts at A and 16 at B, Y gives 35 and 17. In pulses 1 to 22 the only visits to **both** are X7 with order BAAA, X8 with AAABBB and Y4 with BBABBB. For any positive local intervals these orders fit by translating one observer’s dates, including placing the single A between the second and third B on Y4. Thus with separate origins per pulse, [both tables for pulse 23](RECEIVER_843.md#a-failed-clock-and-two-clocks-that-fit) survive. Equal duration per receipt still fails on X23.

Now assume one stationary affine comparison throughout each copy, with arbitrary positive relative rate $\rho_P$ of A to B on copy P. A duration at B is multiplied by $\rho_P$ in A units. Price every gap from one receipt to the next by its full signed word and m postings preceding the opening receipt. A table can use the station, every contact, direction and label mask in the window. Use the same table on both copies. This prices even gaps spanning separate grants. A clock that learns the wait separately is outside the test.

All masks in the archive are 31. Digits 0 to 2 identify the paid door and 3 to 5 identify the payer in ascending contact order. The reader maps reversed intake slots back to the same named contacts. The retained pair pages stay fixed within each copy. Absolute receipt numbers and earlier entries can differ.

## One copy already requires memory

On **Y** the following B gaps both read **1523**, including one posting before the opening receipt. Compare them with the indicated A intervals.

| Consecutive receipts at B | Comparison at A |
|---|---|
| 8/252 to 11/326 | Inside 7/306 to 13/108 |
| 11/342 to 18/56 | Surrounds 13/108 to 16/1244 |

With one earlier entry the A gap words repeat in a cycle of 1523, 2304 and 0415. Let T be the sum of their three positive durations. The first A interval has one cycle plus one 0415 gap, less than $2T$. The second has three cycles. Thus the second B gap must last more than **1.5 times** the first if the A prices transfer. Equal B prices are impossible even allowing an arbitrary relative rate on Y. This excludes all $m\le1$. The preceding receipt at B differs, so the argument stops at two earlier entries.

## One extra equality selects a sign

On pulse 23 A pays 320 and receives from 320 in X at 102–104 and in Y at 288–832. **Assume these two particular gaps have equal duration a.** Their opening payers differ. This equality is a separate hypothesis.

* X at B, 17/382 to 23/38, strictly contains A at 19/188 to 19/190. These two receipts at A give the same word 051423 as X at 23/102 to 23/104, with three earlier entries.
* Y at B, 23/472 to 23/484, lies strictly inside A at 23/288 to 23/832. The B word 152403 matches the X gap above, again with three earlier entries.

For $m=2$ or $3$ both B gaps have the same duration b. Hence $\rho_X b>a>\rho_Y b$, or **$\rho_X>\rho_Y$**. This contradicts the proposed weak stationary sign. The wait across several grants in X and the extra equality at A matter. Nothing here identifies a paid unit with a free ray.

## Which alternatives really fit?

The [replay](intervening.py) supplies positive duration tables and checks the entire order of all 94 receipts, allowing arbitrary positive gaps for other postings. These are feasibility examples selected after reading the records.

* With the extra equality and $m=2$, a family works for $\rho_X=1$ and $\rho_Y=1-1/n$ for every real $n>117$. Thus the strict ordering has no positive minimum separation. Each adjacent date difference is $p n+q+r/n$ by construction. The replay recovers the coefficients exactly from three values. It checks $r\ge-117$ and either $p=0,q\ge1$ or $p\ge1,q\ge-10$.
* Without the extra equality, **two earlier signs suffice** for both rates independently anywhere from 0.99 to 1.01. Keeping the equality, **four earlier signs suffice** on the same range. The fourth earlier posting distinguishes the B gaps. The checks at the two endpoints cover the interval by affinity on each copy.

An independent measurement of the gap across grants at 2013 would test the key transfer. These records alone permit different clock readings. For a comparison avoiding all gaps across grants see [three observers within pulse 23](BRACKETS.md).

Run **python3 -IBS intervening.py** here. Use **python -B acquire_intervening.py** in the simulator environment to repeat the native comparison.
