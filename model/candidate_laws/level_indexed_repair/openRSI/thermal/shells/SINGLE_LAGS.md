# Three single payouts test the delay of a double

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The [two proposed clocks](FIRST_PERIOD.md) at 40 price a receipt and an advance of the mark of 19 differently. Observer 23 can compare the prices using **only payouts of size one**. It can then use the intervening double payout to test the timing assumption. This avoids assuming in advance that the two sizes take the same time to deliver.

[Native books](extra_ten.json.gz) · [Reader](single_lags.py) · [Which updates are local](LAUNCH_CLOCK.md#a-local-comparison) · [A held-out span](TAIL_CLOCK.md)

## An existing return path

Use O, command one after first clearance, zero shift and route, thresholds 113 and 118. Give $N=40,60,80,100,120$ each to 21 and 38, with no further grant. Repeat in the other priority. Count from the purchase. Match the launch at 23 to receipt $j$ at 40 as before. A launch is the completion of a payout containing the issue to 40.

| $j$ | Posting at completion | Previous intake at 23 | Payout at 23 | Next intake at 23 | Next payout at 23 |
|---:|---:|---|---|---|---|
| 1 | 2 | 38 | 40 | 38, 40 | 10, 38 |
| 4 | 20 | 38 | 40 | 38, 40 | 10, 38 |
| 7 | 40 | 10, 38 | 40, 10 | 38, 40 | 38, 40 |
| 10 | 56 | 38 | 40 | 38, 40 | 10, 38 |

Reverse paired **intakes** under reversed priority. Payout order is unchanged. At each of these receipts 40 hears 23 and pays 23 next. The reply appears in that very next intake at 23. In longer purchases the last two rows recur at increments of six in $j$ and 36 postings. These are exact local matches. Other records, including earlier histories and carried counts, can differ.

## Hold out the payout at 7

Use intervals in stationary comparison units on the two clocks. Let $C_j$ be the completion date at 23, $R_j$ the receipt date at 40, $d_j=R_j-C_j$ the total lag, including handling. Only differences of lags will occur. Both [clipped prices](FIRST_PERIOD.md#which-time-comparison) give $R_7=(R_4+R_{10})/2$. Hence

```math
 d_7-d_1=\frac{d_4+d_{10}}2-d_1-
 \left(C_7-\frac{C_4+C_{10}}2\right).
```

Check the midpoint on 23's own clock. If it holds and the three single lags agree, the double has the same lag. More generally, a bound on the single spread plus a bound on the midpoint error bounds the change in lag for the [six-gap phase test](TAIL_CLOCK.md). The other launches in that test still need their own timing checks. Convert errors into the same units. Include a bound on the midpoint error at 40 as well if the prices are only approximate.

**An independent comparison.** At 23 time the interval from completion to the end of the next intake. At 40 time the interval from receipt to reply. Subtract using a calibrated rate or turns of the same steady line. This difference is $d_j$ plus the return lag, including any wait for intake completion. A bound on the variation of that return lag plus the variation of the measured difference bounds the forward variation. A round trip alone cannot separate the two legs. No echo duration is supplied by matching the payments.

## How closely must the singles agree?

Let $D$ be the regular spacing in 40's comparison units for every third receipt, so $R_4-R_1=\beta D$. Write $J=4+3L$ for a later **single**, with even $L$ between 2 and $2r-2$ for $r=N/20$. Then $R_J-R_4=LD$. Suppose the spread of the three single lags at 1, 4 and $J$ is at most $\rho D$, with $0\le\rho<1/10$. Compare durations at 23 by forming

```math
 y=\frac{L(C_4-C_1)}{C_J-C_4},\qquad
 \frac{\beta-\rho}{1+\rho/L}\le y\le\frac{\beta+\rho}{1-\rho/L}.
```

The numerator interval before multiplying by $L$ can differ from $\beta D$ by $\rho D$ and the denominator from $LD$ by the same amount. The bounds are attained by setting $d_1=d_J$ at one extreme and $d_4$ at the other. All intermediate ratios occur by continuity. A sufficiently small common positive base lag preserves order. Every gap at 40 exceeds $D/10$ in both models. The [reader](single_lags.py) checks that each receipt may be placed between its payout completion and the next such completion on the full books. This is sharp for these three lags and order alone. Additional lag or path restrictions can tighten it.

With $\beta_H=98/117$ and $\beta_L=391/468$ the two bands are disjoint precisely when

```math
 \rho<\frac{\beta_H-\beta_L}{2+(\beta_H+\beta_L)/L}
      =\frac{L}{936L+783}.
```

At $J=10$ this is $2/2655$. The bands touch at $87/104$. At $J=34$, available at $N=120$, the limit is $10/10143$. Include measurement uncertainty in $y$ before deciding whether either price survives.

**The spectral test requires a tighter bound.** Use $N\ge60$. Additionally assume the completion dates after the first form an exact regular sequence at spacing $\Delta$ for these sampled launches. Then $y$ is the actual first-to-regular ratio there. By the [phase argument](FIRST_PERIOD.md#clipped-marks), certain answers with at most three occupied energies require $y=2h/l$ for positive integer $h$ and odd $l$. Such ratios are dense. Without a width limit any positive tolerance on the ratio admits a two-energy model.

Impose width at most $117$ in units $h_{\rm P}/(2\Delta)$. For $\beta_L$ the first allowed ratio to enter the band is $66/79$, smaller by $1/36972$. Its entry requires

```math
 \rho\ge\frac{L}{36972L+30888}.
```

For each odd $l\le117$ try the neighbouring even numerators, minimizing $|y-\beta_L|/(1+y/L)$. The reader checks all choices. For $J=10$ the threshold is **$1/52416$**. It is attainable even with exact regular later intervals. Interpolate the later lags linearly from $d_4$ to $d_J$ at the limiting spread and continue with that slope for further samples. Only the three chosen singles have a spread constraint. Over these native lengths the subsequent drift is below $0.001D$, leaving the payment order feasible. The ratio alone cannot certify an upper spectral edge.

**Why 40 units do not suffice.** At $N=40$ the word is `1121`. For either price ratio $y$ take $a=2/(2+y)$ and energies $0,a,2a$ with weights proportional to $1,-2\cos(\pi a),1$. All weights are positive since $1/2<a<1$. The overlap polynomial has roots $\exp(\pm i\pi a)$. It therefore vanishes at separation 1 and at separation $1+y$, since $a(1+y)=2-a$. Projecting onto the third sample for answer two gives every answer exactly with three energies. Two require opposite phases at both separations, hence an odd energy gap with even product with $y$. Thus for $391/468$ the minimum rises from three to four on increasing the purchase from 40 to 60.

## A control using 23's receipt count

What if a completion at 23 is dated by its own number of receipts, with one positive constant rate? Allow a free origin relative to the purchase and price only the sampled completions. The archive can bound the lag variation this requires without a pilot. Use all selected launches from 1 through $J=4+3L$ including the doubles. At $j=4+3k$, $-1\le k\le L$, the receipt count there is $10+9k$ plus one for positive odd $k$. Write $x>0$ for the price of nine receipts in units of $D$. Relative to $d_4$, the lags in those units are

```math
 x-\beta\quad(k=-1),\qquad
 k(1-x)-\frac{x}{9}\mathbf{1}_{k\ {\rm odd}}\quad(0\le k\le L).
```

Subtract the lag at $k=1$ from the first and last. The range must exceed or equal both differences. One increases with $x$, the other decreases. They cross at $x_{\ast}=(L+\beta)/(L+1)$. For either price and also the raw choice $\beta=1$, this is above $9/10$ and at most one. Hence the double at $k=1$ gives a minimum and the two endpoints give maxima there. The **least lag spread in units of $D$** is $19x_{\ast}/9-1-\beta$.

| Last receipt $J$ | 20 to 19 clipped | 79 to 77 clipped | Raw |
|---:|---:|---:|---:|
| 10 | $503/3159$ | $505/3159$ | $1/9$ |
| 34 | $2807/11583$ | $257/1053$ | $1/9$ |

To realize the minima, set the smallest selected lag to $D/100$ and the other selected lags by the formula. Set unselected lags to $D/100$. The reader checks interleaving for all 30 choices of purchase and endpoint $J$ in the ten native books, including the different initial increments. Later lags are free. The conclusion concerns the sampled dates. No elapsed time has been inferred for an empty visit, and no gravitational field is supplied by the lag.

Run `python3 -IBS single_lags.py` here.
