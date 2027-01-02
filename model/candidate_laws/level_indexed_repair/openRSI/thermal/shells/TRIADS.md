# When two clocks agree but the third changes the answer

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Give 60 units each to 3 and 10. Observers 19 and 40 can fit all their fresh receipt marks with one fixed delay each way. Reverse receipt priority and both keep their complete signed entries and carried marks. Yet when they compare with 23, **one priority admits six fixed delays and the other rules them out**. Even allowing arbitrary positive gaps on each observer's clock cannot undo the difference.

The clocks constrain total time from one recorded receipt to another, including handling. A control below gives the very same travel time to every individual payment. We also calculate the least excitation of a proposed instrument that distinguishes the entries at 23 during the delay discrepancy.

[Preparation and recurrence](WARNING.md) · [Native records](warning.json.gz) · [Exact replay](triads.py) · [A different instrument at 19](TRIT.md)

## Which events are compared?

Use command one at first clearance, zero shift and route, thresholds 113 and 118. Admit a joint purchase of $N=20r$ at each of two donors for positive integer $r$. The left donor is 3 or 21, the right one 10 or 38. Ordinary priority receives from lower numbers first, reversed from higher numbers first. Start each book at the purchase cut. Count receipts from one. Count signed entries, issues and receipts together, separately from one.

For a mark from X read at Y, keep the largest X receipt in the causal past of that entry at Y. Use zero for everything before the cut. A **fresh advance** $X_i\to Y_j$ means that this maximum first increases to exactly $i$ at receipt $j$. A jump past $i$ gives no such pair for $i$. This convention includes paths through other observers.

19 and 40 already keep the opposite receipt mark. To reconstruct the comparisons with 23, match the eight books by issue and receipt, in order on each directed link. Carry the latest indices along these matches and take maxima. This computes the causal past by induction on local entries and matched predecessors. The replay checks the two endpoint reconstructions against the actual carried marks. Comparisons involving 23 require this retrospective exchange of records. No extra labels are sent during the trial.

Use strictly increasing local dates. Translate them to one observer's units by fixed positive affine conversions for this trial, consistent around the triangle. Origins and gains are free. Respect the order of local entries and matched payments. In these units define the total delay and its width over the advances of each ordered pair by

```math
d_{XY}(i,j)=t_Y(j)-t_X(i),\qquad
W_{XY}=\max d_{XY}-\min d_{XY}.
```

The advances and local orders retain every comparison between dated receipts. Any earlier mark in the causal past is dominated by the latest one, which arrived at this receipt or earlier. When these comparisons are strict, the other entries can be inserted in causal order in the open intervals between fixed dates. Equal dates on unrelated books impose no order. This is a feasibility test. No observer is given elapsed time by a schedule.

## A sharp test using two pairs of endpoints

In the table write $(i,k,m,j)$ when **all three** advances occur,

```math
X_i\to Y_j,\qquad X_i\to 23_k,\qquad 23_m\to Y_j .
```

Write $T$ for the duration on 23 from $k$ to $m$ in the second comparison. The first has $k=m$. Use the results from the indicated first grant through every larger multiple of 20 per donor. At smaller positive multiples all six delays can be constant. Reversed 3 and 10 admits all six constants at every grant in this family.

| Priority | Donors | First grant | X to Y | First comparison | Second comparison | $q=m-k$ | Entries at 23, inclusive |
|---|---|---:|---|---|---|---:|---|
| Ordinary | 3 and 10 | 20 | 40 to 19 | (1,3,3,2) | (4,12,14,5) | 2 | 22–26 |
| Ordinary | 3 and 38 | 20 | 40 to 19 | (1,3,3,2) | (4,13,15,6) | 2 | 24–28 |
| Ordinary | 21 and 10 | 40 | 40 to 19 | (1,3,3,2) | (7,22,24,9) | 2 | 42–46 |
| Both | 21 and 38 | 40 | 19 to 40 | (2,10,10,4) | (5,17,20,7) | 3 | 33–38 |
| Reversed | 3 and 38 | 40 | 19 to 40 | (8,28,28,10) | (5,17,19,7) | 2 | 33–37 |
| Reversed | 21 and 10 | 60 | 19 to 40 | (11,37,37,13) | (5,18,20,7) | 2 | 35–38 |

Subtract the three delays for a comparison. Both endpoint dates cancel.

```math
d_{XY}(i,j)-d_{X,23}(i,k)-d_{23,Y}(m,j)=t_{23}(m)-t_{23}(k).
```

The change of the right side from zero to $T$ gives the result. If each gap between consecutive receipts at 23 lasts at least $\tau>0$, then

```math
S=W_{XY}+W_{X,23}+W_{23,Y}\ \ge\ T\ \ge\ q\tau .
```

Even without a calibrated lower bound, $T>0$ excludes simultaneous constants. If all six directions must stay within $\epsilon$ of their own constants then $\epsilon\ge q\tau/6$.

**This describes the entire test for upper bounds on widths.** For six nonnegative allowances it suffices that the three indicated allowances sum to at least $q\tau$. Indeed the replay constructs dates with the entire required width in any one of the three directions and the other five constant. Rescale in time and take convex combinations of the three assignments. The same events enter every assignment. A width is a maximum of linear differences, so the interpolated widths fit any split of the required sum. Centre each range for the equal-error test. In particular each pair of observers alone can use fixed delays. The obstruction is specific to the three directions together.

## A quantum reading on the same interval

Ask 23 for the last two signed entries, each with its other party, including the entry just made. Use independently stopped copies at **every** posting in the indicated interval. All answers within each window differ. For example ordinary 21 and 38 has, starting one posting earlier, an issue to 40, a receipt from 38, an issue to 10, a receipt from 38, an issue to 38, a receipt from 10 and a receipt from 38. The six adjacent pairs differ even though several single entries repeat.

Assume the [passive instrument conditions](../../phase_marks/SIX_READINGS.md#the-sharp-bound). All answers must be certain on one undisturbed autonomous evolution with a fixed detector and no outside stop information. Include all signals, control, memory, timing and power in the time-independent generator bounded below. Call its finite mean excitation above the lower bound $E$. Use energy units conjugate to the dates above. Multiplying durations by a gain divides energy by that gain.

The two columns below give **sharp minima of $ES/(\pi\hbar)$**. In both columns $S=T$ at attainment.

| Readings $n$ | Posting gaps per receipt gap | Free dates, strict order only | With $S=q\tau$ and all receipt gaps at 23 at least $\tau$ |
|---:|---|---:|---:|
| 4 | 2, 1 | $9/4$ | $16/5$ |
| 5 | 3, 1 or 1, 3 | $16/5$ | $36/7$ |
| 6 | 2, 2, 1 | $25/6$ | $36/7$ |

For free dates the [distinct reading bound](../../phase_marks/SIX_READINGS.md) gives $ET/(\pi\hbar)\ge(n-1)^2/n$. Equal posting gaps throughout the window attain this. Each set of dates extends to the other books with the full width on any one of the three directions.

### Why the least delay variation costs more

At $S=q\tau$ each of the $q$ receipt intervals must last exactly $\tau$. Now try splitting each of these into equal posting gaps within that interval.

* With four readings, in units of $\tau/2$ the dates are $0,1,2,4$. The differences include every integer from one to four.
* With five readings, in units of $\tau/3$ the dates are $0,1,2,3,6$ or their reflection in the midpoint. The differences include one through six.
* With six readings, in units of $\tau/2$ the dates are $0,1,2,3,4,6$. These also give one through six.

Write $b$ for the last integer, and $\Delta=T/b$. Each positive difference gives a zero of the spectral average of the corresponding time translation. This follows from orthogonality for different certain answers and cancellation of the common earlier evolution. The [finite clock bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives $E\Delta/\hbar\ge b\pi/(b+1)$. Thus $ET/(\pi\hbar)\ge b^2/(b+1)$. A uniform superposition of $b+1$ levels at excitation energies $2\pi\hbar j/((b+1)\Delta)$ for $0\le j\le b$ gives an orthonormal basis at those steps. Read the required answer at each sampled basis vector. Unused vectors may receive arbitrary answers.

No unequal split within a receipt interval improves this.

* Two unequal gaps between three distinct readings cost $E\tau/\hbar>2\pi$ by [the three-zero inequality](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split). Multiplying by two or three exceeds the respective four- or six-reading optimum.
* Three gaps between four distinct readings, unless all equal, cost $E\tau/\hbar>18\pi/7$ by [the four-reading exclusion](SPLIT.md). Doubling exceeds the five-reading optimum.

Thus equality fixes the posting dates within this window in the stated units. These are minima for the **one detector task** with causal dates on all the books. The attaining Fourier instruments encode the answers for the specified stops on one preparation. They supply no dynamics for the rest of the network.

## How to check all grants

Run `python3 -IBS triads.py` here. For the clock inequalities also run [split.py](split.py), [six_readings.py](../../phase_marks/six_readings.py) and the earlier [six-gap checks](../../phase_marks/six_gaps.py) in their directories. The following is a finite induction on the integer service rule.

1. Check all eight books and both raw endpoint series against the 32 balanced native trials at $N=20,40,60,80$. Also compute $N=100,120$ by the [payment recurrence](warning.py). These last two are the bases for adding 40 to either residue class of balanced purchases, at both donors together.
2. In each base use the [initial segment and extra block](WARNING.md) for its placement. Compare the cuts after one and two extra blocks. Each donor pays in full on every active visit through both cuts. Lane, next doors and all other balances agree between cuts, with both donor balances falling by 40. At the cuts all payments have arrived. Adding 40 per donor therefore inserts one copy of the block before the unchanged remaining service. All comparisons in the table and test windows already occur through the first cut.
3. The latest known receipt numbers of 19, 23 and 40 at **each of the eight observers** increase by 12, 36 and 12 respectively between the cuts, all starting positive. The latest known posting number of 23 increases by 72. Maxima and increments commute with these shifts, so fresh advances and signed comparisons in each inserted block and the remaining service translate exactly. For 3 and 10 the identical endpoint control persists by the [balanced formula](WARNING.md).
4. To witness feasibility, impose inequalities $t_v\ge t_u+c$ on adjacent dates, advances, and the required posting gaps. An upper bound gives a reverse inequality. For the instrument checks, repeat the causal reconstruction with **every** posting at 23 dated, preserving the original receipt comparisons as well. A payment from 23 now carries its issue position for purposes of this reconstruction. The stored positive lower delays and width allowances give integer inequalities after a common rescaling. The replay raises dates from zero and checks every inequality directly, including the actual widths. There are 120 assignments for the receipt test and 108 for each instrument column.
5. For the two bases, every index retained anywhere at the first cut has its shifted date exactly one common positive duration later at the second cut. This includes the last local index of each dated book, the last receipt of 23, the positions of retained receipts among its postings and the latest known posting of 23 at each worker. Any comparison crossing the cut must use a retained index, or one dominated by such an index. Thus copying the block and translating subsequent dates by that duration preserves all inequalities, including those across the join. Iterate. Hardware limits still apply to direct replays.

## What the clocks leave open

A common duration for every **individual** payment is feasible. As an existence proof, assign issue $j$ of payer $u$ in service block $b$ the number $100b+4r(u)+j$, where $r$ ranks the eight payers from zero in the chosen priority and $1\le j\le3$. Add 40 for the receiving entry. Each payer is on the opposite side from its recipients. In a block no observer both pays and receives, the three doors visit each live neighbour at most once, and receipt order is exactly the required priority. All entries precede those of the next block. This assignment leaves handling times variable. It gives no physical significance to a block number.

The smallest new physical comparison is to time the intervening issues at 23 and match those same payments at their recipients. A measured wait separates handling from travel. An independently established energy ceiling for the detector would bound the delay variation from below. Without such a calibration variable service remains possible. These books alone fix neither a light travel time nor a source of curvature. No benchmark grade changes.
