# What can 40 decide with its own clock?

**OW-26 and OW-27 · 2a and 2b · bounded opening 1486.** There is an exact test of stationary rate contrasts using the dates of 40's receipts and the two books of carried marks. **No dates from 19 are needed.** Its clock must give equal elapsed readings on the shared prefixes. On command zero at 312 and 728 the answer is an interval. If 40's receipt gaps are uniform the contrast must be below $23/22$. If the gaps are unknown the measured order alone still permits $15/11$.

[Records](fronts.json.gz) · [Preparation and clock assumptions](PILOTS.md#what-was-compared) · [Earlier duration bounds](ACKNOWLEDGEMENTS.md) · [Exact reader](envelope.py)

## A decision from 40's dates

On the first lap, match the signed histories through receipt 93 at both ends, separately for each priority. The [common signed past](../past_93.py) includes both endpoints through receipt 93, even when every matched issue in the other six books is traced back. This comparison omits private grant logs. The rate contrast is an extra premise. Give each observer the same local elapsed readings on the identical prefixes. Use strictly increasing dates and one conversion factor per trial. In 40's units, the date of a receipt at 19 is s in one trial and $qs-\phi$ in the other. Origins are free and $q\ge1$. For the square-root proposal, the first trial is 728 and the other 312. Then $q=15/11$.

Allow waits on every path. A mark covering a receipt must have had time to travel from that receipt. Earlier versions can be delayed or included with later ones. We test precisely the causal comparisons on the **two endpoint books**. No constant processing times or independently dated intermediate events enter. Use nonnegative lower times $l,r$ for 40 to 19 and back in the first trial, $L,R$ in the other. Write $V=l+r$ and $U=L+R$. First require strict room beyond each lower time. This includes positive travel with no specified floor.

Let $b(k)$ be the date of 40[k]. For $0\le i\le30$ use

```math
c_i=b(1+3i),\qquad e_i=b(3+3i+(i\bmod2)),\qquad w_i=e_i-c_i .
```

The marked comparisons are exactly the following chains and their consequences in the two local orders.

* At 19[2+3i] the new mark is $1+3i$ from 40.
* At date $e_i$ observer 40 first knows 19[2+3i].

The [reader](envelope.py) checks all plateaux, including both initial zeros. We have $e_i\le c_{i+1}$. A later start can therefore shorten the interval available after 40's first acknowledgement.

**Necessary and sufficient test.** Require $w_i\gt \max(U,V)$ for every i. For all $i\lt j$ require

```math
\boxed{(q-1)(c_j-e_i)+U+qV<w_i+w_j.}
```

For zero floors this tests $q\lt 1+(w_i+w_j)/(c_j-e_i)$ whenever the denominator is positive. A failing pair names four dates at 40 that exclude the contrast. For uniform receipt gaps the tight pair is $i=0,j=30$, with widths 2 and 2 and intervening gap 88. Even a model free to choose **all** of 19's dates cannot rescue $15/11$ in that case.

**Four readings with a tolerance.** Suppose only the dates at 40[1], 40[3], 40[91] and 40[93] are available. If they are respectively within $\delta$ of 1, 3, 91 and 93 in one affine calibration, the same pair excludes $15/11$ for $\delta\le77/13$ under strict travel inequalities. At the central values the violation is $(q-1)88-4=28$. The largest correction from the four errors is $2(1+q)\delta$. This is a prediction for the proposed measurement. The receipt numbers themselves do not give these elapsed readings.

**Proof and reconstruction.** For 19[2+3i] require

```math
c_i+l<s_i<e_i-r,\qquad c_i+L<q s_i-\phi<e_i-R.
```

After checking the widths, such an $s_i$ exists exactly when

```math
q(c_i+l)-e_i+R<\phi<q(e_i-r)-c_i-L.
```

Take the largest lower and smallest upper endpoint. A lower endpoint from j and an upper from i give the displayed pair test. The reverse order and the same index follow from the widths. For instance the same-index slack is $(q+1)w_i-U-qV$, and for a reversed pair the additional separation helps. Choose any interior phase and take the midpoint of each intersection. The dates are already ordered. Insert 19[1] just before the first, and all other 19 receipts just after the preceding chosen one, retaining the strict margins. All 186 reports then fit. One may deliver each advancing number at its first covering cut, delaying skipped versions until covered. This constructs an endpoint comparison with waits. With zero floors the remaining postings in each trial can be dated as well. The marks give the order induced on the two endpoint receipt lists. Insert the other postings in a linear extension consistent with the chosen endpoint dates, breaking ties only among incomparable postings. Equivalently, take the latest assigned endpoint date in each posting's past and add a small increasing offset along the remaining order. Use a common earlier bound for an empty past, and offsets below the smallest positive gap among distinct endpoint dates. This extension gives no shared timing rule across trials at the other six stations.

If a known floor can be attained, use weak inequalities throughout provided both directions are positive and the dates remain strictly ordered. The strict version avoids this convention. The lower bounds below also hold for weak travel inequalities by reducing the floors and passing to the limit.

## When only the 31 reply durations are available

Use 40's first-acknowledgement indices $1,3,7,9,\ldots,91,93$. Write $t_i$ for the 31 consecutive gaps. These are full round trips including waits. For strict comparisons an exact test is

```math
t_i>\max(U,V),\qquad t_i+t_j>U+qV+(q-1)\sum_{i<k<j}t_k\quad(i<j).
```

Indeed replacing $c_i$ by the earlier first acknowledgement can only help. Conversely place each later start arbitrarily close to this earlier date and fill in the remaining receipts in order. A finite set of strict margins survives. Thus no extra dates have been assumed.

For durations symmetric about the middle trip, keep **both the individual bounds and the comparisons of mirrored trips**. The pair tests alone can miss a travel floor. For example take $q=1$, $U=2$, $V=0$ and all trips of length $3/2$. Each pair sums to more than two and every individual trip is too short. With the individual bounds included, the mirror tests suffice. To see this, centre the dates of 40 on the middle of that trip, using the first-acknowledgement dates as starts. Subtract the constant offset $(ql+R-qr-L)/2$ from the phase bounds above. Under reflection the lower bounds become the negatives of the upper bounds. If every mirrored pair passes, zero lies in every shifted interval.

### Exactly four dates

With no specified floors, let a and b be the lengths of 40[1] to 40[3] and 40[91] to 40[93]. Let W be the time from 40[3] to 40[91]. The four readings by themselves exclude $q=15/11$ **exactly when** $(a+b)/W\le4/11$. Origin and common clock units cancel.

The outer pair proves necessity of $a+b\gt(q-1)W$ for a fit. To see sufficiency set 40[3] at zero. Choose a point p strictly between zero and W with $(q-1)p\lt a$ and $(q-1)(W-p)\lt b$. Such a point exists by the strict sum inequality. Use $\phi=(q-1)p$ in the phase test for the 31 consecutive trip intervals above. Both outer intervals pass. Inside the middle interval start at zero and move 28 times toward p, each time dividing the remaining distance to p by $2q$. Each resulting interval from x to y satisfies $qx-y\lt\phi\lt qy-x$. The final interval straddles p and also passes. The reconstruction above inserts all other dates. In particular, for any error allowance above $77/13$ the four readings can move just beyond the limiting errors in the helpful directions, giving a fit.

### Sharp spread tests on one clock

With no specified floors, normalize the shortest duration in the compared group to one. Set $m_i=1$ for members and zero elsewhere. For each group in the table let

```math
z_{15}=m_{15},\qquad z_{15\pm k}=\max\left(m_{15+k},\ \frac{q-1}{2}\sum_{15-k<i<15+k}z_i\right),\quad k=1,\ldots,15 .
```

| Trips timed at 40, indexed from zero | Infimum of longest divided by shortest at $q=15/11$ |
|---|---:|
| All 31 | 38.58510… |
| 16 even, starting at 40[1], 40[7], …, 40[91] | 26.05747… |
| 15 odd, starting at 40[3], 40[9], …, 40[87] | 19.52528… |

To prove necessity, average each duration list with its reversal. The linear inequalities, group lower bounds and group upper bounds survive. The resulting durations must dominate the recursion. Conversely the recursion passes the mirrored comparisons weakly. Add a positive amount to the middle and just beyond the maximum at each successive pair, then let those amounts tend to zero. This approaches the displayed values on the complete pair of books. Strict comparisons exclude equality since the largest compared pair in each row is forced by the inner sum. The 16 even trips have the [matching outward payer groups](LATENCY.md#which-messages). The spread on outward travel alone is a [different comparison](ACKNOWLEDGEMENTS.md#keep-all-the-order-information-when-comparing-the-16-identical-intakes).

### Two groups together

Suppose the even trips all have duration one and the odd ones all have duration h after choosing units. For zero floors the longest comparisons of each parity require

```math
(q-1)(14+15h)\lt2,\qquad (q-1)(14+13h)\lt2h.
```

At $h=14/15$ both bounds on q are $15/14$. Decreasing h tightens the second, increasing h tightens the first. This is sharp because shorter mirrored pairs of a given parity enclose less time. Thus equal durations within each group already exclude $15/11$.

More generally at $q=15/11$ take the larger of the two within-group spreads. Its sharp infimum is

```math
\frac{107256972656250}{3138428376721}=34.1753769\ldots
```

Normalize the minimum even duration to one and call the minimum odd duration h. Use the same averaging and recursion with floors 1 and h respectively. The outer even bound is nondecreasing with h. The outer odd bound divided by h is nonincreasing, by scaling the recursion to floors $1/h$ and 1. At $h=11/15$ the last two pairs both take the inner sum branch, so the last duration is q times the preceding one. The two normalized bounds coincide and give the displayed fraction. The recursive values increase outwards within each group and attain the floors at the centre and its neighbours. Adding strict margins as above approaches the bound. Equality is excluded by strictness on the last pairs. The two groups need no common price. No clock measurement establishing either spread is assumed.

## A stronger prediction for a free release

At fixed travel floors the infimum duration at 40 between its first and 93rd receipts follows from the same symmetry. With $M=\max(U,V)$, start at $H_0=M$ for the middle trip. The least total for the middle $2k+1$ trips obeys

```math
H_k=\max(H_{k-1}+2M,\ qH_{k-1}+U+qV).
```

The first bound is the two individual widths and the second is the mirrored comparison. The symmetric construction above approaches both requirements at once by taking the new durations just above $(H_k-H_{k-1})/2$ computed with the actual inner total. This sharpness concerns the two books only.

Under the [static vacuum, fixed radii and no-shortcut assumptions](RELEASE.md#what-must-be-true-of-the-records), let $a=F_{40,312}J_{312}$ and $b=F_{40,728}J_{728}$ be the minimum single traversal times in 40's proper units. Put $U=2a$ and $V=2b$. Let P be the full proper duration of the 728 trial at 40. The same period proposal gives $\sqrt q P$ at 312. The elapsed time between 40[1] and 40[93] is common and cannot exceed P. Thus $P\ge H_{15}$. In the following expressions the arguments of H are U and V.

```math
\begin{aligned} D_{312}/J_{312}&=\sqrt q\,P/a\ \ge\sqrt q\,H_{15}(2,0)>1025.92,\\ D_{728}/J_{728}&=P/b\ \ge H_{15}(0,2)>1030.30 . \end{aligned}
```

The inequalities use homogeneity and monotonicity. They keep a different floor in each trial, even when no ratio of the two optical times is given. The [release implication](RELEASE.md#proof) with $C=15/11$, $n=1$ and $\gamma=3/8$ now gives

```math
\boxed{\tau_{t,H}|\Delta A_t|>1025.92\,(3/8)\log(15/11)>119.32.}
```

Here H in the subscript denotes the higher mass, t the station with the larger fractional lapse drop, and A the initial inward acceleration of local proper range on release. No label ordering of the masses is assumed. Test both choices if needed.

This is a necessary observer prediction conditional on the specified clocks and geometry. The record check supplies the causal comparisons. It does not supply a free probe, a source mass, stationary conversion, or elapsed optical times. The [equal-rate alternative](FRONTS.md#what-remains-possible) still fits order alone.

Run **python3 -IBS envelope.py** here. The reader constructs both books near all three spread limits, tests a changed ordering of durations with exactly the same range, and checks the one-clock rejection and the release constants by rational arithmetic.
