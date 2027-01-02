# Observer 10 can put a price on the wait at 23

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The [three observers](NEXT_PAIR.md#why-the-extra-wait-fits-the-same-books) allow two further answers arbitrarily close to the six-stop energy budget by waiting long enough. **A measured upper bound on just one more delay width gives a positive increase in the budget.** Observer 10 already has the two needed receipts.

Use command one at first clearance, thresholds 113 and 118, zero shift and route, and the original equal purchases at 21 and 38, from 40 each in multiples of 20. Give 10 no grant. Keep the two priorities separate. Read the [eight signed pairs](NEXT_PAIR.md#what-23-records) on reproducibly stopped copies with one autonomous passive detector, certain answers and all power, timing, memory and control included. These are signed posting stops. The [completed update test](REVISIT.md) is separate.

## Two round trips

Let $t_i$ be the date of signed posting $i$ at 23, $T=t_{38}-t_{33}$ and $S\ge T$ the [three receipt delay widths added together](TRIADS.md#a-sharp-test-using-two-pairs-of-endpoints). Use the same affine clock conversions throughout, including the fourth observer. Match every issue to its receipt, carrying the largest known receipt number from each source. A delay is the time from the source receipt to the receiving receipt on a fresh increase of its mark. Width means the difference between largest and smallest such delay on that direction.

| At | Earlier receipt | Mark of 23, signed position | Back at 23, ordinary / reversed | Later receipt | Mark of 23, signed position | Paid by posting |
|---|---:|---|---|---:|---|---:|
| 40 | 4 | 10 at 19 | 22 / 21 | 7 | 20 at 38 | 39 |
| 10 | 8 | 17 at 33 | 37 / 38 | 10 | 20 at 38 | 40 |

The return from 10 carries mark **9**, so it already includes receipt 8 in its past. The return need only put an upper bound on the earlier arrival. The [reconstruction](fourth_wait.py) checks the causal past of every listed comparison on [six native trials](warning.json.gz). Through posting 42 on the smallest purchase both donors always pay three, spending at most 24 and 27 net. More initial credit preserves all these payments by induction.

Let $W$ be the width from 23 to 40 and $W'$ the width from 23 to 10. Put $v=0$ for ordinary and $v=1$ for reversed priority. Then

```math
 t_{39}-t_{38}<W+t_{22-v}-t_{19},\qquad
 t_{40}-t_{38}<W'+t_{37+v}-t_{33}.
```

Indeed, the later receipt in each row follows its paying issue. Its delay exceeds the wait on the left. The earlier receipt precedes its return, so its delay is shorter than the displayed local span. Their difference is bounded by the corresponding width. For an upper bound on the increase, measuring those two delays suffices. No constancy on the other links is required.

The first comparison shows how waiting at 39 can lengthen an earlier trip. The second uses only a span **inside the six readings**. If $W'\le wS$, then

```math
 t_{40}-t_{33}<2T+W'\le(2+w)S .
```

In particular the unbounded waiting construction at fixed $S$ forces the fourth width to grow. An external date or a direct clock comparison is still needed to give $w$. Counting receipts cannot supply it.

## The action increment

Use $p=6$ for arbitrary dates. Use $p=7$ if $S=3\tau$ with all receipt gaps at 23 at least $\tau>0$. In each case $E$ is conjugate to the clock used for $S$. For every finite measured upper bound $w\ge0$,

```math
 \boxed{\displaystyle
 \frac{ES}{\pi\hbar}\ge
 \frac{(p-1)^2}{p}+\frac{8-p}{3\pi^2(p-1)(2+w)^2}.}
```

For example $w=1$ raises the two constants by more than 0.00149 and 0.00060 respectively. For a covered instrument on this trial, either improved constant can replace its six-stop counterpart in [the prediction for 19 and 40](TWO_FALLS.md#the-prediction), subject to the same independent geometric and source premises. Observer 10 participates in the timing test. Any physical apparatus it adds must respect those premises.

### Why arbitrary early dates suffice

The right side is below 4.18 for $p=6$ and below 6 for $p=7$. Restrict attention to costs at most those cutoffs.

* For $p=6$ all five early gaps must then agree. In units of $\pi\hbar/E$, if the shortest occurs once, twice or three times, the [five-gap bounds](../../phase_marks/SIX_READINGS.md#unequal-spacings) exceed 4.18 in total. With four shortest and the longer one off centre the total exceeds 4.25. For the central pattern $l,l,h,l,l$ we have $l\ge2/3$ and $l+h>2$, hence $l<(4.18-2)/3$ and $1.5<h/l<2.4$. The [second sector](../../phase_marks/TEN.md#reducing-the-possibilities) applies with run two and four adjoining shortest gaps. It forces $l>0.780$, a contradiction.
* For $p=7$ each of the three receipt gaps lasts exactly $\tau$. Unequal parts in either split give cost strictly above 6 by the [unequal split bound](TRIADS.md#why-the-least-delay-variation-costs-more).

Thus with $\Delta=T/(p-1)$ the early dates in steps are $0,1,2,3,4,p-1$. All first $p-1$ positive differences occur. The last two dates remain arbitrary.

### From the deadline to excitation

Write $s=S/T\ge1$, $X=(H-E_0 I)\Delta/\hbar$ and $M=(2+w)(p-1)s$. In units of $\Delta$ all eight dates fit within $M$. Apply the [rounded spectrum estimate](NOISY_PAIRS.md#when-only-the-latest-date-is-bounded) at zero error. Briefly, after recentering at $M/2$, rounding to the $p$ Fourier nodes gives eight vectors spanning at most $p$ dimensions. The original eight are orthonormal. The sum of squared changes is therefore at least $8-p$. With $d(X)$ the distance to the nodes capped at $\pi/p$, this sum is at most $8(M/2)^2\langle d(X)^2\rangle$ since $M/2\ge p-1>2p/\pi$. The clock remainder gives

```math
 \frac{E\Delta}{\hbar}\ge \pi(1-1/p)+\frac{2}{3\pi}\langle d(X)^2\rangle .
```

Multiplying by $(p-1)s/\pi$ gives the stated right side with its first term multiplied by $s$ and its second divided by $s$. This is increasing for $s\ge1$ because the first coefficient exceeds the second. The minimum at one proves the claim. No equality claim is made for this correction.

Run `python3 -IBS fourth_wait.py` here for the archive and arithmetic, with `python3 -IBS ../../phase_marks/ten.py` for the sector bound.
