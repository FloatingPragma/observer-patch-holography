# One more mark at 23 restores both prices

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The [return comparison](RETURN_PRICES.md) excludes two proposed clocks at 40 when 23 prices only its receipt count and the conversion is stationary. Give 23 access to the same advancing mark from 19 that 40 uses. **Both prices now fit every causal comparison on all twenty records**, for one set of parameters across preparations. The new readings at 23 distinguish different accounts of the delivery time.

[Native books](extra_ten.json.gz) · [Replay](relay_mark.py) · [Binary detector](FIRST_PERIOD.md) · [Timing the return](SINGLE_LAGS.md)

## What each observer can read

Use the same command-one O and X purchases, zero shift and route, thresholds 113 and 118 after first clearance. Both 21 and 38 get $N=40,60,80,100,120$ units each. X adds one at 10. Repeat with the opposite priority.

Let $M_u$ be the latest receipt number from observer $u$ that has reached the reader since the purchase. Use zero before the first one arrives. The [directed payment matches](two_returns.py) propagate these counts in causal order. The native archive gives signed books and both endpoint mark histories. At every completed intake and payout of 23 the [service replay](warning.py) also reads the carried counts, subtracting the initial 121 at 19 and 122 at 40 and clipping below zero. The two methods agree. A readout at 23 must have access to this information. A signed book without the marks need not suffice.

At 23 let $c$ be the cumulative intake count and $d$ the number of issues after the payment to 40 in the associated payout. Set $d=0$ if it contains no such payment. The [next doors](LAUNCH_CLOCK.md) cycle through 40, 10, 38. At intake completion the size and next door already determine $d$. On these purchases $d$ is zero or one.

## A family of consistent dates

Choose a common mark price $t\ge0$ and $0\le\theta\le1$. The table gives a possible translation into comparison units for these observers. Each row uses local information. The constants include free choices of origin.

| Event | Date in this comparison |
|---|---|
| Receipt $j$ at 40 | $j+t M_{19}$ |
| Receipt $j$ at 19 | $j+t M_{40}+t+1/9$ |
| Completed intake at 23 | $(c-\theta d)/3+t M_{19}+1/9$ |
| Completed payout at 23 | $(c-\theta d)/3+t M_{19}+2/9$ |

The intake to payout interval, the factor of three and the price rule are supplied for this construction. None is a measured duration. Constant changes of unit and origin preserve the comparisons if the translations change with them. Those translations compose through the third observer because they use the same assignments at every shared event. This suffices for the listed dates. More general frame changes and field predictions remain open.

**Proof on the complete books.** Write each assigned date as $a+t b$ at each of $\theta=0,1$. Along local order and the directed payment edges propagate the maximum earlier $a$ and the maximum earlier $b$ independently through undated events. At each dated event its constant exceeds every comparable earlier constant by at least $1/9$, and its coefficient never decreases. The [finite check](relay_mark.py) verifies both inequalities through all eight books of each trial. Interpolate in $\theta$. All causal comparisons are strict for every $t\ge0$. The finite order can then be extended to the other events. No scheduler date or universal clock enters.

**Which time is left undetermined?** Write $C_j$ for 23's payout completion containing payment $j$ to 40, $R_j$ for the matched receipt. Here $c=3j-2+d_j$, and the clipped mark at this completion equals the one delivered to 40. Therefore

```math
 R_j-C_j=4/9-\delta d_j,\qquad \delta=(1-\theta)/3.
```

A different relative origin shifts all lags together. At $\theta=1$ the lag is constant. At $\theta=0$ the difference in lag between a first issue in a double and a single is minus one third. The same signed records permit both choices. Each payment even arrives after its payout is complete in these assignments.

## Hold out launch 7

The [earlier test](SINGLE_LAGS.md) used three singles. In O, $d_1=d_4=d_{10}=0$ and $d_7=1$. At 40 every third receipt from 4 onwards advances by $D=3(1+t)$. At 23 form the local reading

```math
 \frac{C_7-C_4}{C_{10}-C_4}
 =\frac12+\frac{\delta}{2D}\quad\text{on O},\qquad
 \frac12\quad\text{on X}.
```

At $t=77/79$ the predictions on O are $1/2$ for constant lag and $1/2+79/2808$ for $\theta=0$. The same endpoints at 19 and 40 allow both. Fix the preparation and candidate parameters before checking an independent phase or duration at 23. A counter driven only by the proposed dates would return them by construction. No absolute rate or origin is needed. Assigning a different time to the double changes a dimensionless reading, so the choices are physically distinguishable if that comparison is available.

## A two-energy clock for the same reading

Ask for the payout size at 23, sampling launches 1, 4, 7, 10 and every third thereafter. In X all answers are one. For O keep the [autonomous detector assumptions](FIRST_PERIOD.md#which-time-comparison). Use identical preparations, one time-independent Hamiltonian for the full apparatus, a fixed passive readout and certain answers. Assume that the proposed completion intervals give the evolution durations in 23's calibrated units. A trigger that passes the date or the answer to the detector would invalidate the test.

Relative to $C_4$ and in units of $D$, put $\beta=(3+2t)/D$ and $\epsilon=\delta/D$. The first four dates are $-\beta,0,1+\epsilon,2$ with answers `1121`. The alternation continues at even integers for one and odd integers plus $\epsilon$ for two.

**Exact criterion.** With two occupied energies a gap $g$ in units $h_{\rm P}/(2D)$ works exactly if

```math
 g\in\mathbb Z_{>0},\qquad g\beta\in2\mathbb Z,\qquad
 g(1+\epsilon)\in 2\mathbb Z+1 .
```

Purify a mixed preparation with an idle reference. After removing a common phase the overlap at separation $u$ is $w+(1-w)\exp(-i\pi g u)$. Certain different answers require zero overlap, forcing equal weights and an odd phase index. The gaps $1+\epsilon$ and $1-\epsilon$ both have to give odd indices. Adding gives integral $g$. The gap from the first to the third sample adds $\beta$ to the first of these gaps, proving the even condition. Conversely, with equal weights project onto the ray at the second sample for answer one. The conditions put every sample on this ray or its orthogonal partner as required.

* For $t=19/20$ the first ratio $98/117$ forces $117$ to divide $g$. A gap of 117 works at $\theta=1$ or $7/10$. At $\theta=0$ the smallest gap is 351 since $g=117k$ requires $371k/3$ odd.
* For $t=77/79$ the ratio $391/468$ forces $936$ to divide $g$. At $\theta=1$ no such gap works and [four energies are necessary and sufficient](FIRST_PERIOD.md#clipped-marks) from 60 units. At $\theta=0$ the extra phase index is $158k/3$ for $g=936k$ and can never be an odd integer. But **$\theta=155/158$ admits two energies**. Here $\delta=1/158$, $\epsilon=1/936$ and $g=936$ gives the first index 782 and adjacent indices 937 and 935.

More generally $\theta=1-3/(158k)$ works with $g=936k$ for each positive integer $k$. The midpoint fraction moves from one half by only $1/(1872k)$. Arbitrarily small positive timing uncertainty can therefore hide a two-energy fit at high frequency. Conversely a certified spectral width below 936 in the stated units excludes every two-energy member for this price with exact answers and dates. Width from 117 up to that cutoff still permits a two-energy realization of the first price with constant lag. The two-energy criterion already applies at $N=40$.

Run `python3 -IBS relay_mark.py` here. The proof establishes a common assignment of dates and a conditional prediction for a microscopic clock. Which duration a separate line records, its spectral coverage, and the link from a measured source to a free gravitational response all remain open.
