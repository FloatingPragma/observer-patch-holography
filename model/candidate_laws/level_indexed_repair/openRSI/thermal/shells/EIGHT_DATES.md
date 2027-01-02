# When do the first six answers fix the last two waits?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 23 can give eight different answers. Observers 19 and 40 can each time an interval containing all eight. This gives a test of a proposed energy and clock calibration **before either station releases a probe**. Under a sufficiently low budget the later stops must be equally far apart, even if no clock formula is supplied for them.

[The eight answers](NEXT_PAIR.md#what-23-records) · [Native records](warning.json.gz) · [Earlier delay comparison](TRIADS.md) · [Exact check](eight_dates.py) · [Imperfect readings](NOISY_PAIRS.md)

## Two enclosures

Use command one at clearance, zero shift and route, thresholds 113 and 118. Give 21 and 38 equal grants of $40,60,80,\ldots$ in one purchase. Keep the two receipt priorities separate. No additional grant at 40. Ask 23 for the previous and current signed entry at each posting from 33 to 40 on separately stopped copies. Number all entries from one after the purchase. At 19 and 40 count **receipts** from one. Use the [eight-book comparison](TRIADS.md#which-events-are-compared), carrying the largest known posting at 23 and the largest known receipt elsewhere through matched payments.

| Station | Latest local receipt before 23's posting 33 in the agreed order | First receipt seeing at least 39 | First receipt seeing at least 40 |
|---|---:|---:|---:|
| 19 | 5 | 8, sees 43 | 8, sees 43 |
| 40 | 4 | 7, sees 39 | 8, sees 44 |

At 23, receipt 5 of 19 arrives as a mark at posting 33. Receipt 4 of 40 arrives at 22 or 21 depending on priority. The [replay](eight_dates.py) checks all six archived trials. By receipt 8 at both stations, donors 21 and 38 have always given three per visit and their peak net spends are 27 and 30. Increasing the purchases preserves those payments and the entire comparison by induction on the recurrence.

Use strictly increasing dates respecting matched payments. Translate intervals and conjugate energies using fixed positive affine clock conversions that agree around the triangle. In 19's units start $U_7,U_8$ at the smaller of the two station durations in the relevant column, starting at that station's left endpoint. If 23 times its receipt 17 to receipt 21 (posting 33 to 41), also take the minimum with this local duration for each bound. Let $T_i$ be 23's duration from posting 33 through answer $i$. Thus $T_i<U_i$ for $i=7,8$. Each interval is timed on one clock. No shared origin enters this test.

Let $S$ be the sum of the three [receipt delay widths](TRIADS.md#a-sharp-test-using-two-pairs-of-endpoints) on 19 to 40, 19 to 23 and 23 to 40. Then $S\ge T_6$. Only this shorter span is assured by that argument. Write $\tau>0$ for an independently established lower bound on all receipt intervals at 23, when available.

**Why time receipt 21 as well?** With a receipt floor $\tau$ the two outside clocks alone are too loose for the tight budget below. Receipt 8 at 19 sees posting 43, already past receipt 22 at posting 42. Its interval covers more than $5\tau$. At 40 even the shorter interval starts before posting 22 or at its causal predecessor, and ends after posting 38, so it too covers more than $5\tau$. Under $S=3\tau$ the six-stop bound then gives $EU_8/(\pi\hbar)>60/7$ using just the outside intervals. The independent duration at 23 can sharpen this test while keeping postings 39 and 40 untimed.

## Which dates are forced?

Use the [autonomous instrument hypotheses](../../phase_marks/EIGHT.md#assumptions-and-sharp-constants) with certain answers. All resources must be included in $E$. The table concerns $ET_8/(\pi\hbar)$, **including the last two waits**.

| Condition | Sharp minimum $A$ | Budget $B$ forcing the displayed dates | Dates relative to posting 33, in steps $\Delta$ | Implied $ES/(\pi\hbar)$ at budget $B$ or less |
|---|---:|---:|---|---:|
| Free dates | $49/8$ | $307/50$ | 0,1,2,3,4,5,6,7 | $\ge35/8$ |
| $S=3\tau$ | $64/9$ | $57/8$ | 0,1,2,3,4,6,7,8 | $\ge16/3$ |

In the first row $\Delta=T_6/5$. In the second $\Delta=\tau/2$. A sufficient test for the budget is $E_{\max}U_8\le B\pi\hbar$ with an independent excitation ceiling. Withhold the last two dates. Each proposed observer description must predict the same two intervals $\Delta,\Delta$ after conversion. An extra timing input or a detector unable to stop inside an intake can invalidate this implication. Posting counts alone establish neither dates nor a detection accuracy.

The free result follows from [eight arbitrary dates](../../phase_marks/EIGHT.md). For attainment in each row the [date witnesses](NEXT_PAIR.md#what-replaces-the-minimum) fit the payment order with $S=T_6$. The sampled dates give every positive difference up to the final step. The [Fourier clocks](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) of size eight and nine attain the respective minima. Sharpness is for the stated dates and answers, with no condition on reproducing the rest of the apparatus.

## Why the tight receipt clock fixes both waits

Use durations in units of $\hbar/E$. Receipts 17 through 20 are postings 33, 35, 37, 38. At $S=3\tau$ each receipt gap lasts exactly $\tau$. If either two-part split is unequal, [the unequal split bound](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split) gives $\tau>2\pi$. The last two waits cost at least $4\pi/3$ by the same bound for unequal waits or the run bound for equal waits. The total exceeds $B\pi$.

Thus under the budget the first six dates have steps 0,1,2,3,4,6 in units $l=\tau/2$. All first six multiples give overlap zeros, so $l\ge6\pi/7$. Unequal final waits would cost more than $2\pi$ in addition to $6l$, again too much. Call their common duration $h$.

If $h\ne l$, the overlap vanishes at $l,h,2l,2h$. By the [two-zero inequality](../../phase_marks/QUARTERS.md#two-distinct-zeros) and the budget,

```math
 16/3 < l+h\le (B-24/7)\pi/2<2\pi.
```

Put $r=|l-h|/(l+h)$. For $l>h$, $r\le B\pi/(2(l+h))-2<1/10$ by $6l+2h\le B\pi$. For $l<h$, $r=1-2l/(l+h)<1/10$ by the preceding bounds. The next lemma excludes both. Thus $h=l$ and the eight differences in the table give the claimed minimum by the run of eight zero moments.

### Two unequal lengths with both doubles

If $0<r\le1/10$ and all four zeros hold, then $l+h>2\pi$. Use the initial spectral distribution of $X=(H-E_0 I)/E$, $x=(l+h)X/2$, $y=rx$, and $s(y)=\sin(y)/y$ extended continuously at zero. Define

```math
\begin{aligned}
D={}&x+(3.17\sin x+2.72\cos x)\cos y\\[2pt]
 &-(0.48\sin x+0.79\cos x)x s(y)\\[2pt]
 &+(-0.09\sin 2x+0.46\cos 2x)\cos 2y .
\end{aligned}
```

The first two products use sums and differences at $x\pm y$, since $x s(y)=\sin(y)/r$. The last uses the two doubles. Hence $\langle D\rangle=(l+h)/2$. This modifies the [three-zero certificate](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split) by multiplying its last term by $\cos 2y$. Its tail proof still applies for $x\ge51$ since that term remains bounded by 0.5 in modulus.

For $x\le51$ take all $(x,y)=(0.03i,0.003j)$ with $0\le j\le i\le1700$ and use rising diagonals. The [integer replay](eight_dates.py) uses the same [Taylor evaluator](../../phase_marks/six_gaps.py) through argument 51, with $\sin 2x=2\sin x\cos x$ and $\cos 2x=\cos^2 x-\sin^2 x$. Each input differs from its rounded value by less than $2\cdot10^{-8}$. The sum of absolute coefficients of the resulting products is below 80, with at most three factors of modulus at most $1+2\cdot10^{-8}$. Thus the error is below $10^{-4}$. The least rounded value exceeds 3.17.

In absolute value the second derivatives in $xx,xy,yy$ are bounded by 56,31,23 respectively. Use coefficient norms $4.2,0.925,0.5$, $|s'|\le1/2$, $|s''|\le1/3$ by integration, and at most 2 from the last term for each derivative. Linear interpolation on these triangles costs at most $(56a^2+62ab+23b^2)/8$ for $a=0.03$, $b=0.003$ by the coordinate variance bounds. Subtracting both errors leaves $D>\pi$, proving the lemma.

## A held-out gravity comparison

In either row of the table set $C$ to the last column's number. Let $K$ be the [six-stop constant](TWO_FALLS.md#before-either-release), respectively $25/6$ or $36/7$. In 19's units an excitation floor $E\ge\pi\hbar J$ is given by

```math
 J=\max\left(\frac{K}{S},\frac{36}{7U_7},\frac{A}{U_8},
 \min\left(\frac{C}{S},\frac{B}{U_8}\right)\right).
```

The last term covers both possibilities. Within budget the dates force $C/S$. Above budget $E/(\pi\hbar)>B/U_8$. When $S=3\tau$ and $U_8\le4\tau$, the dates required within budget cannot fit because $T_8<U_8$. Thus $E/(\pi\hbar)>57/(32\tau)$ in that case.

**A ninth question.** A duration of $4\tau$ to receipt 21 at $S=3\tau$ is feasible for both priorities. The replay assigns dates $0,2,6,8,12,18,20,22,24$ in units of $\tau/6$ through posting 41, checking the orders, widths and the [periodic continuation](TRIADS.md#how-to-check-all-grants). Now require the same detector to give the signed pair at posting 41 too. The last four answers are distinct. Unequal gaps among these four imply $E\tau/(\pi\hbar)>18/7$ by the [three-gap bound](SPLIT.md). With equal thirds, postings 33, 35, 37, 38, 39, 40, 41 have dates $0,3,6,9,10,11,12$ in units of $\tau/3$. The only repeated answer in this list is at 35 and 41 under ordinary priority. Their difference 9 is covered by 33 and 38. All differences 1 through 12 give zeros, so $E\tau/(\pi\hbar)\ge36/13>18/7$. Thus for this additional question and measured duration one may raise $J$ to at least $18/(7\tau)$, without assuming any equal splits.

Under **all** the [static band, survey and source coverage conditions](TWO_FALLS.md#which-gravity-hypothesis-is-tested) on these same trials, use $L=G\pi\hbar J h_1$ in the [two-release prediction](TWO_FALLS.md#the-prediction). If $(2+c)L\ge1$ the calibration fails. Otherwise 19's inward acceleration has a lower bound and 40's an upper bound through $m\ge L(1+d)/(1-(2+c)L)$. This uses the covered instrument as the source and leaves both releases out of the calibration. Changing time units by a common positive factor scales $J$ inversely. A common offset cancels. Testing the conversions, source coverage, survey and accelerations remains open. The [external grant](EXTERNAL.md) changes the preparation and shows why hidden control must be included.

Run `python3 -IBS eight_dates.py` and `python3 -IBS ../../phase_marks/eight.py` here. [Two explicit time assignments](next_pair.py) check attainability.
