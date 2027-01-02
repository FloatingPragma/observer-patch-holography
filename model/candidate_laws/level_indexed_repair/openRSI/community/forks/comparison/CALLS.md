# Can 33 count the reports directly?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** Yes, for four tested choices of when to replace a payment. Observers 1, 37 and 7 decide from their own collector issues. Observer 33 can read all twelve joint frequencies from its book. Giving each completed trial one vote reproduces the [four work surveys](ADVANCE.md), including their differing entropy gains. At two settings, moving a few replacements while keeping their rates fixed breaks the prediction.

The timing matters even at fixed volume. We exhibit two-sided changes at D that preserve every entry of its work matrix and the measured frequency of three simultaneous contact marks at a comparison. The conditional entropy changes to first order. **No area depending only on that work matrix can make this entropy stationary if these schedule changes are admitted.** There is a separate geometric test. Only the middle of this one path admits a real three-vector description of all seven contact frequencies by squared volumes.

[Records](calls.gz) · [Native acquisition and exact replay](calls.py) · [Law](../../../../SPEC.md) · [Handling time](NESTED.md) · [An angle still missing](HULL.md)

## Local decisions and the comparison at 33

Use level-indexed repair v0.1. The final law has not been found. Continue the [same settled seventeen-worker release](../source/README.md), Level 2 seed 1492 with 14 million at 58, blank labels, one resident, both receipt priorities and both traversal orders. This is another preparation after settlement. The laboratory controls the grants and waits for clearance. The old books remain intact. No observer uses the number of service steps as elapsed time.

Give 33 one unit. At this surplus each receipt pays for one issue. After any issue to collector 136 the transfer clears. If the sender is a specified leaf and its local rule calls for replacement, give that leaf one unit. Otherwise end the trial and give the next unit to 33. Each leaf counts only its own collector issues since this test began. This is a supplied funding protocol on the ordinary repair law.

For A through D use the corresponding three rates $\gamma$ of [ADVANCE](ADVANCE.md#which-reports-count). On collector issue $k$ give one replacement if
$$
 \lceil k\gamma/2\rceil-\lceil(k-1)\gamma/2\rceil=1 .
$$
Each turn of three issues at a leaf contains two collector issues. At the end of a full pattern the number of grants per turn is exactly $\gamma$. We also tested the following changes, chosen by calculating branch replies from the old recorded doors. Indices start at one and repeat in the indicated blocks.

* A2 flips the decisions at positions 3 and 6 of every 24 at 1, and 13, 27, 64 and 128 of every 160 at 7.
* D2 replaces every collector issue at 7 except 26, 70 and 72 of each 72.
* Dp and Dm use exceptions 25, 49, 72 and 22, 46, 72 respectively. Dp3 and Dm3 additionally move 1's sole replacement from position 1 to 3 of every six. Keep 37 unchanged throughout these D comparisons.

After a completed trial let $J$ name 33's last door and $Y$ the subset of 96, 38 and 0 whose last issue paid 33. A contact is marked when either end last paid the other, giving $Y\cup\{J\}$ after identifying a door with its neighbour. These are last reports at a matched cut. No simultaneity convention enters.

33 calls the three branches in the order 96, 38, 0. A call returns if 33 next books a receipt from that branch. Otherwise 33 needs fresh funding. Within a branch the only exits are a return and final collection. Thus the latest return bit for each branch is precisely its inward answer, including any intervening leaf replacements. At a cut the last call has failed, so $J\notin Y$. The replay first matches every payment and grant on all seventeen books, then checks those same return bits from 33 alone.

## What was run and what follows exactly

The recorded prefix extends to the first completed trial at or after three times the longest listed branch period in issues at 33. On each branch after the indicated number of calls, every local door has returned to its start, the replacement counter is back at the start of its block and the last call is a loss. The replay checks those statements. The continuation has one moving unit and no other admission during a transfer. Each next issue and return therefore repeats from these data, regardless of the other two branches. Blank labels and earlier receipt ordinals cannot affect the door sequence. This proves the counts for a complete cycle, with adequate storage, from the measured prefixes.

| Schedule | Issues recorded at 33 | Periods in calls to 96, 38, 0 | Trials implied in a complete cycle | All twelve frequencies match work | $H(J\mid Y)$ in nats |
|---|---:|---|---:|---|---:|
| A | 2,130 | 192, 710, 35 | 792,153 | No | 0.6777568663 |
| A2 | 2,130 | 384, 710, 175 | 7,921,530 | Yes | 0.6777286113 |
| B | 1,833 | 87, 611, 22 | 1,943,215 | Yes | 0.6761425665 |
| C | 1,734 | 141, 577, 473 | 64,011,385 | Yes | 0.6740787795 |
| D | 2,112 | 123, 703, 27 | 1,292,065 | No | 0.6789703118 |
| D2 | 2,109 | 123, 703, 81 | 3,876,195 | Yes | 0.6777515971 |

For branch $i$ take its binary return word $w_i$ of length $n_i$. In turn $t$ beginning with zero, just after the call to $j$, the last replies have indices $t$ for $i\le j$ and $t-1$ for $i>j$. Count a report only if $w_j(t)=0$. The start is consistent since the three final bits are zero and each initial last door points away from 33. Use $\operatorname{lcm}(n_i)$ turns. Fix the turn modulo the least common multiple of the three pairwise gcds. The remaining three periods are coprime since at each prime only the largest exponent can still have a positive remainder after removing the second largest. The Chinese remainder theorem gives the exact product of reply counts within each residue. Sum these products.

For B and C the original periods are pairwise coprime. With $r_i$ the measured fraction of returns on calls to branch $i$, this gives
$$
 P(J=j,Y)=\frac{\prod_{i\in Y} r_i\prod_{i\notin Y}(1-r_i)}{3-\sum_i r_i}
 \quad(j\notin Y).
$$
The replay checks the rates against the closed purchases, this formula and all seven [contact minors](MASKS.md#3-the-common-first-variation) on A2, B, C and D2. A shared divisor alone need not spoil agreement. On A the 192 and 710 words have 75 and 329 returns, so exact independence of those two words on a common period would require a half-integral number of double replies. D also misses agreement, with integral target counts. These controls show why the mean rates alone do not fix the joint report.

## Equal work and equal triple frequency

On each of the four further D schedules the three periods are 123, 703 and 81. Let $N=3{,}876{,}195$. Add the two tables for Dp and Dm, or the two tables for Dp3 and Dm3. Each sum equals twice the complete D2 table, entry by entry. Relative to D2, the changes in counts for $|Y|=0,1,2$ are
$$
 \mathrm{Dp}:(2244,-5191,2947),\qquad
 \mathrm{Dp3}:(2244,-4488,2244).
$$
Dm and Dm3 give the respective negatives. Form $P_+$ by counting 2244 cycles of Dp and 2947 of Dm3. For $P_-$ use Dm and Dp3 in those proportions. Use one vote per trial. These relative numbers of cycles are chosen to cancel the triple change. At the end of each cycle the three leaf counters and doors close together and the last call is a loss. Thus the blocks can also be concatenated by the laboratory on the same history. This statement follows by the period proof. The long concatenation was not run.

Let $P_0$ be the D2 table normalized by $N$ and set $P_t=P_0+t(P_+-P_0)$ for $-1\le t\le1$. Each rational point is obtained by counting whole cycles. Derivatives use the smooth extension of these frequencies. The contact triple probability is $1/5$ throughout. All three branch ratios, the rates of the leaf grants and the marginal of $J$ are unchanged. The work comparison fixes the **same** work response by [whole-turn balance](ADVANCE.md#which-changes-are-actual-purchases) throughout. A real change of physical shape or of other detector data could still accompany these interventions.

Put $s=525844/6707109415$. The derivatives of the three probabilities for $|Y|=0,1,2$ are $(-s,s,0)$. At D2, conditional on $Y$, the $3-|Y|$ legal doors are equally likely. By [the conditional first variation](MASKS.md#3-the-common-first-variation),
$$
 \left.\frac{d}{dt}H_{P_t}(J\mid Y)\right|_0=-s\ln(3/2).
$$
The magnitude lies between 0.0000317888 and 0.0000317889 nats. Direct endpoint scores are 0.6777833767 at $-1$ and 0.6777197989 at $+1$. Either work area is constant here. Any application of the entropy ceiling to this experiment must therefore justify its admissible changes, its area and its information set. In particular the pair counts cease to equal the work minors. The [stationarity test on matching tables](ADVANCE.md#which-area-gives-one-gain) retains its stated scope.

## Which descriptions of the seven contacts remain possible?

Suppose a single Gram matrix has as principal minors the seven measured probabilities that specified contacts are marked. This is a testable reading of lengths, pair areas and volume. It is stronger than requiring the triple alone. Write $a,b,c$ for the three singles, $d,e,f$ for pairs 12, 13, 23 and $g$ for the triple. Put
$$
 h=ab-d,\quad i=ac-e,\quad k=bc-f,\quad
 X=g-abc+ak+bi+ch,\qquad \Delta=X^2-4hik .
$$
Here $h,i,k$ are the required squared moduli of the off-diagonal entries. In a real matrix the determinant forces $X$ to be twice their signed product, hence $\Delta=0$. For a complex Hermitian matrix the product contributes its real part, so $\Delta\le0$. Conversely with $h,i,k>0$ and positive principal minors, either criterion suffices in its domain. Choose two off-diagonal entries positive and the phase of the third with cosine $X/(2\sqrt{hik})$. Positive leading minors give positivity. For the real case the phase is zero or $\pi$.

On $P_t$ the seven probabilities are affine. The replay verifies $h,i,k>0$ by interval bounds, and recovers the coefficients $c_j$ of $\Delta(t)$ by exact interpolation at seven integers since the degree is at most six. Values outside the test interval serve only for polynomial arithmetic. The check gives
$$
 c_0=0,\qquad -c_1-\sum_{j=2}^6|c_j|>4.8\,10^{-7}.
$$
Thus **only $t=0$ works for real displacements**. Positive $t$ admits a complex Gram description of these contacts. Negative $t$ excludes even that description. This statement concerns one matrix representing all seven readings. No quantum detector response is assumed or derived. A different interpretation in which only some contact frequencies give spatial comparisons remains possible.

## Replay

Run `python3 -IBS calls.py`. With the model environment `python3 -IB calls.py --acquire` repeats the two traversal orders for both receipt priorities, checks the opening against the archived books and compares every uncompressed byte. The entropy bounds use the rational [logarithm bounds](../price.py) with all positive conditional inverse probabilities at most four. Decimals in the entropy tables are rounded down within $10^{-10}$.
