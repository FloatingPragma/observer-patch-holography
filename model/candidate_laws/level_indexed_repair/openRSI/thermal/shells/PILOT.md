# How many light echoes must fit between two payments?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At 40 start a light pulse towards 19 on receipt 1. Reflect it immediately and send the next pulse as soon as each echo returns. Count returns through receipt 3. On another copy do the same from receipt 91 through 93. **One of these two short intervals must admit at least 52 echoes** if the proposed change of clock rates is correct. With the spherical fit to the full scan the minimum becomes **73**. No conversion to seconds or metres is needed.

These are predictions for a new instrument. The [signed records](fronts.json.gz) contain payments and carried marks. They contain no timed light pulses. The [replay](pilot.py) checks the inputs and the inequalities after the original [crossing test](FRONTS.md).

| Account of the records | Longer of 40[1,3] and 40[91,93] | 40[1,93] |
|---|---:|---:|
| Two settings with rate contrast 15/11 | at least 52 | at least 390 |
| Same contrast with the spherical scan below | at least 73 | at least 550 |
| One equal-rate example | 5 | 184 |

In each of the first two rows **the same interval** works in both settings. Use an ideal pilot that measures the minimum reciprocal travel time available to any of the causal transfers. A slower pilot needs a certified upper bound on its round-trip cost relative to this minimum. Divide the time bounds below by that factor before rounding down. A count shortfall can reject the joint assumptions only after checking the path, trigger, overhead, detection and absence of disturbance on the copies.

## What the existing books establish

Use the first exposure after the cut with command zero, both priorities separately, X at 3 and $1040-X$ at 10. Compare $X=312$ and $728$. For an index i at 40 take the first receipt at 19 carrying at least i, then the first at 40 carrying at least that new index. Starting at 1 gives 31 consecutive returns
$$
40[c_i]\prec19[2+3i]\prec40[c_{i+1}],\qquad
c_i=1+3i-(i\bmod 2),\quad 0\le i<31.
$$
Here $c_{31}=93$. The signed histories through receipt 93 have the [same payment past](../PAST_93.md) at each end across the two trials. The carried marks also agree. The pilot would be a separate test of how much time these transfers leave available.

Assume that the same past gives the same elapsed readings at each end, with the same initial clock preparation. Hidden donor information, additional local phases or different histories of the measuring apparatus could violate this premise. In each trial use a stationary conversion $R_X$ of 40's intervals to 19's units, allowing arbitrary origins. The two count pairs at 19 and 40 are $(132,180)$ and $(180,132)$. [Square-root durations](README.md#a-test-of-the-clocks) with fixed station gains over the same complete exposure give $q=R_{728}/R_{312}=15/11$. An independently measured contrast can replace this clock assumption.

Let $j_X>0$ be the minimum one-way flight time in 40's units, the same in either direction within that trial. Require each recorded crossing to cost at least this much, even through relays. All additional waiting times are free to vary. Let $j_*=\max(j_{312},j_{728})$.

## The two-setting bound

Write $X_k$ for the duration at 40 from $c_k$ through $c_{31-k}$, and $Y_k$ for that at 19 from $2+3k$ through $92-3k$. For $k=0,\ldots,14$ the outer interval encloses $Y_k$, which encloses $X_{k+1}$. Use the first enclosure on 312 and the second on 728. The common past allows the middle interval to transfer between them. Thus
$$
X_k\ge Y_k/R_{312}+2j_{312},\qquad
Y_k\ge R_{728}(X_{k+1}+2j_{728}).
$$
The central interval $d=X_{15}$ itself contains $40[45]\prec19[47]\prec40[49]$, so $d\ge2j_*$. Set $a=(j_{312}+qj_{728})/j_*>1$. In units of $2j_*$ the recurrence multiplies by q and adds at least a. Therefore
$$
\frac{X_0}{2j_*}\ge q^{15}\frac d{2j_*}+a\sum_{k=0}^{14}q^k,\qquad
\frac{\max(\Delta_{40}(1,3),\Delta_{40}(91,93))}{2j_*}
\ge\frac{X_0-X_1}{4j_*}\ge\frac{q^{14}}2(q-1+a).
$$
The last step uses $X_0-X_1\ge(q-1)X_1+2aj_*$ and iterates the bound on $X_1$. With $a>1$ the two budgets exceed 390.35 and 52.41 round trips. This argument requires neither the spherical equations nor an absolute duration. It also requires $X_0/d>q^{15}>104$.

## How much does geometry add?

Use the [static spherical band](RELEASE.md) with fixed station radii, common $\lambda$, and $F^2=1-2M/r-\lambda r^2>0$ throughout. Let H and L denote larger and smaller mass. Write $u$ for the smaller endpoint ratio $F_H/F_L$, at station t. The other ratio is $qu<1$. The station t is 40 for H at 728 and 19 for H at 312. No mass ordering needs to be selected in advance.

On the intervening band $W_H=rF_H^2$ is concave for nonnegative $\lambda$ and increasing otherwise. Its minimum is at t since $W_L=W_H+2(M_H-M_L)$. Thus $u\le F_H/F_L<1$ everywhere. Take radial flight between aligned stations or require fixed angular separation and the same admissible paths within the band in both trials. Each optical length element
$$
\sqrt{dr^2/F^4+r^2d\Omega^2/F^2}
$$
increases by a factor in $[1,1/u^2]$ from L to H. The minimum optical travel time obeys the same bounds. Multiplying by the lapse at 40 gives $j_{728}/j_{312}\in[u,1/u]$ when H is 728 and $j_{312}/j_{728}\in[qu,q/u]$ otherwise. In either case **$a\ge1+u$**.

Two ways to bound u are available.

* **A bearing and radius ratio on the two trials.** On a direct oblique light ray compare the local angle sines at t and the other station s. In H,
  $K=W_H(r_s)/W_H(r_t)=(r_s/r_t)^3(\sin\theta_s/\sin\theta_t)^2$
  by the [ray relation](OPTICS.md). The same ratio in L is $K/q^2>1$. This identifies the ordering if both are measured with registered radial frames. Subtracting $W_H$ from $W_L$ at both ends gives $u^2=(K-q^2)/(q^2(K-1))$. These optical readings are still to be made.
* **Extend the same clock fit across the eleven funding settings.** Put $z=(2X-1040)/1040$. The two independent count rows force [the squared common duration](README.md#what-to-test-with-light-and-a-released-probe) $D^2=D_0^2(1+Bz)$ and $D^2M$ affine in z. Positivity at $z=\pm1$ gives $|B|<1$. The mass increases with B's sign because the slopes of the two counts have opposite signs. At $z=\pm2/5$ divide the squared clock ratio at t by the corresponding squared common-duration ratio. This gives $u^2=(1-2|B|/5)/(q(1+2|B|/5))>11/35$.

In the latter case the budgets exceed 550.42 and 73.96. Even a 1% upper allowance per round trip still requires 73 returns in the selected short interval. The claims concern an uninterrupted train in each specified interval. Missed echoes or an unmeasured relay delay spoil that comparison.

## Why the count test matters

In the [equal-rate account](FRONTS.md#what-remains-possible), give intermediate receipts the date $i+f(i)$, using the latest opposite mark f from the cut. Set each terminal receipt to 312 and allow a tail until 624. Comparable receipts differ by at least one unit. Use a flat comparison with endpoints half a unit apart and the other workers together at the midpoint. A path between consecutive endpoint receipts on any chain costs at most half a unit of flight. Entering an endpoint requires a receipt and each issue there follows a receipt. Thus the intervening events fit with positive slack. One can date each free event as early as its predecessors and flights allow, adding a sufficiently small positive delay on each edge of this finite order. At 40 the dates at 1, 3, 45, 49, 91, 93 are 1, 5, 89, 96, 180, 185. One round trip takes one unit. This example gives 4 and 5 short returns and $X_0/d=184/7$. Other equal-rate assignments could give more echoes.

There is **no finite upper bound on $X_0/d$** from the proposed rates and optical geometry alone. In the [square-root construction](FRONTS.md#what-remains-possible) replace the base 2 in intermediate dates by any $b\ge2$. The normalized dates still increase strictly across every transfer, since the power advances by at least one and square roots of endpoint counts differ by at most a factor of 1.5. The ratio becomes $(b^{185}-b)/(b^{96}-b^{89})>b^{89}$. For each finite b a sufficiently large common multiplier on the gains and durations pays every fixed flight cost, leaving the geometry unchanged. A bound on curvature alone supplies no upper limit on the waits. No energy or clock dynamics fixing these durations have been established.

Run `python3 -IBS pilot.py` here. The checks use the archived marks, reconstruct the signed order and test the numerical bounds with rational arithmetic. The optical example is synthetic.
