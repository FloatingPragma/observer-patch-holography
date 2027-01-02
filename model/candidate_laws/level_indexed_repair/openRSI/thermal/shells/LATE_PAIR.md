# How the gap between two late readings changes the price

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 23 gives [eight different signed pairs](NEXT_PAIR.md#what-23-records). If the two extra readings can wait a long time, how close can one autonomous detector get to the cost of the first six? **In the seven-position clock test, the answer depends on whether those two readings must stay close together.** Allowing a separation that grows faster than the square root of the wait can reduce the leading price by more than a factor of three.

Use the original balanced purchase of 40, 60, 80 or a larger multiple of 20 each at 21 and 38, command one after first clearance, zero shift and route, thresholds 113 and 118. Either priority works. Require the [fixed passive detector](NEXT_PAIR.md#the-prediction-from-the-first-six) on identical independently stopped copies with certain answers, ordered reproducible dates and finite mean excitation $E$ including all power, memory and control. The instrument receives no index or timing information. This question requires individual posting stops even inside an update.

**Which stops matter?** Every limit below uses the individual entries. On the balanced purchase, posting 37 is inside an intake from 10 and 38, posting 39 inside a payout to 40 and 10. [Both priorities](first_period.py) give completed ends at postings 33, 34, 35, 36, 38 and 40 in this segment. An instrument restricted to completed updates can use [four signed answers](FOUR_CYCLES.md) or [payout sizes](FIRST_PERIOD.md). Neither requires either interior stop. The cost here is for the entire apparatus needed to give the answers at 23, wherever its energy is held.

## Three sharp limits

Use the elapsed span $T$ at 23 from posting 33 through 38 and the sum $S\ge T$ of the three directed delay widths in [the comparison with 19 and 40](TRIADS.md#a-sharp-test-using-two-pairs-of-endpoints). Use consistent affine conversions and energy conjugate to that clock. Put

```math
 x=\frac{ES}{\pi\hbar},\qquad
 \Delta=\frac{T}{p-1},\qquad
 r=\frac{t_{39}-t_{33}}{\Delta},\qquad
 s=\frac{t_{40}-t_{33}}{\Delta}.
```

Use $p=6$ for free dates and $p=7$ when $S=3\tau$ with every receipt gap at 23 at least $\tau>0$. The table gives **lower bounds on the limit inferior**, each attained as a limit by suitable instruments and dates. Here $f$ is the [one-generator action function](../../phase_marks/RESETS.md#sharp-action-for-a-bounded-number-of-switches).

| Case | Quantity | Sharp lower limit |
|---|---|---:|
| $p=6$, $r\to\infty$ | $r(x-25/6)$ | $5/2$ |
| $p=7$, $s\to\infty$ and $s-r=o(\sqrt s)$ | $s(x-36/7)$ | $3$ |
| $p=7$, $s\to\infty$ with unrestricted separation | $s(x-36/7)$ | $6f(\arccos\sqrt{5/12})/\pi$ |

The last coefficient lies between **0.9688381930 and 0.9688381932**. The [rational check](late_pair.py) brackets it using the two-atom formula for $f$. These are asymptotic results. A measured width bound at a fourth observer can [exclude the long waits](FOURTH_WAIT.md).

## What the lower edge of the spectrum has to do

Pass to a subsequence approaching a finite lower limit. The [early-date exclusion](FOURTH_WAIT.md#why-arbitrary-early-dates-suffice) then forces the dates in steps of $\Delta$ to be $0,1,2,3,4,p-1$. Their differences include every integer from 1 to $p-1$. Write $X=(H-E_0 I)\Delta/\hbar$ for the nonnegative spectral variable on the initial preparation. Orthogonality makes $\langle e^{iaX}\rangle=0$ at every nonzero date difference, including the two late readings. The [clock remainder](NOISY_PAIRS.md#a-lower-bound-on-the-clock-remainder) obeys

```math
 0\le \langle R_p(X)\rangle
 =\langle X\rangle-\pi(p-1)/p
 \le\frac{\pi}{p-1}\left(x-\frac{(p-1)^2}{p}\right).
```

For $p=6$ the [ground-node proof](LINEAR_WAIT.md#sharp-leading-coefficient-for-long-waits) applies directly with the new stop at $r$. It uses only the first five zero moments and orthogonality to all six early samples. It gives $\liminf r\langle R_6\rangle\ge\pi/2$. This proves the first row.

For $p=7$ the early dates omit position 5. Group the spectrum by nearest node $\theta_j=2\pi j/7$ for $0\le j\le6$, resolving ties consistently. The squared distance capped at $(\pi/7)^2$ has mean $O(1/s)$ by the remainder bound. The first six zero moments then imply mass $1/7+o(1)$ at each group by Fourier inversion.

On the zero group the remainder grows from zero with derivative seven. Conditional on this group, $sX$ is tight because $R_7(z)/z$ is bounded below by a positive constant up to $\pi/7$. Take a weak subsequential limit $Y$ there and put $m=\mathbb E Y$. We have

```math
 m\le\liminf s\langle R_7(X)\rangle.
```

Indeed near zero use $R_7(z)\ge(7-\epsilon)z$, the group mass and bounded continuous truncations of $sX$. The conditional probability outside any fixed neighbourhood tends to zero. Increase the truncation and send $\epsilon$ to zero.

Put $U=e^{i(r-5)X}$ and $V=e^{i(s-5)X}$. Along a further subsequence let $r/s\to t\in[0,1]$ and take limits of all conditional means. The means of $U$ have the same limit in every group, and likewise for $V$. To see this, multiply each by $e^{i(5-l)X}$ for early date $l$. The six resulting expectations vanish, and $5-l$ runs over all nonzero residues modulo seven. In each group the multiplier converges in mean to its value at the node. Fourier inversion gives the assertion. Thus the common means are $\mathbb E e^{itY}$ and $\mathbb E e^{iY}$.

If $s-r=o(\sqrt s)$, the ratio $\bar U V$ differs in mean within each group by $o(1)$ from $e^{i(s-r)\theta_j}$. This follows by Cauchy–Schwarz on the uncapped part and the vanishing probability of the rest. The overall mean of the ratio is zero. Any limit of $s-r$ modulo seven must therefore be a nonzero integer modulo seven, by summing the geometric series. The two common means must both vanish, since multiplying a nonzero common mean by these different phases cannot give another common mean. Thus $m\ge\pi/2$ by the two-orthogonal-readings bound. This proves the second row.

## Lower bound for arbitrary separation

Write $a_0=\sqrt{5/12}$, $u=\mathbb E(e^{itY}+e^{iY})/2$ and $c=\mathbb E\cos((1-t)Y)$. By orthogonality $\langle|U+V|^2\rangle=2$. Keep the contribution of the zero group and apply Jensen's inequality to the other six. Thus $14\ge 2+2c+24|u|^2$, giving

```math
 |u|^2\le(6-c)/12\le a_0^2+(1-t)m/12
```

by $1-\cos z\le z$ for $z\ge0$. Apply the supporting trigonometric inequality for $f(\arccos a_0)$ to an equal mixture of $Y$ and $tY$. Its mean phase is $u$. For the magnitude $C$ of the two supporting coefficients, the formula in [the one-generator proof](../../phase_marks/RESETS.md#sharp-action-for-a-bounded-number-of-switches) gives $C\le\sqrt{(1+\pi)^2+1}<12a_0$. Hence

```math
 \frac{1+t}{2}m
 \ge f(\arccos a_0)-C(|u|-a_0)
 \ge f(\arccos a_0)-\frac{C(1-t)m}{24a_0}.
```

This implies $m\ge f(\arccos a_0)$, proving the third lower bound.

## Realizing the limits without changing the books

In the first two rows the [slow two-level construction](NEXT_PAIR.md#what-replaces-the-minimum) at $S=T$ gives $r=L$, $s=L+1$ for large multiples $L$ of $p$, with excess $(p-1)/(2L)$. The [date extension](NEXT_PAIR.md#why-the-extra-wait-fits-the-same-books) preserves the required widths.

For the last row start with those seven-position dates. Take $s=8+7k$, $d=\lfloor s^{3/4}\rfloor$, $r=s-d$ for large positive integers $k$. Move only posting 39 earlier to $r$. It is an issue between receipt 38 and issue 40. Advancing it within that gap preserves every directed order and all receipt dates, so the three widths still work. This construction uses separate dates for the two issues.

We give finite positive spectral laws with **exact** orthogonality for the eight specified samples. Let $0<a<a_0$. Take a nonnegative two-atom variable $Y$ attaining $f(\arccos a)$ with $|\mathbb E e^{iY}|=a$. Write $m=\mathbb E Y$, $b=\mathbb E e^{iY}$. Start with mass $1/7$ in each group. In the zero group use $X=Y/s$. We construct the other six groups within $O(1/d)$ of their nodes, with conditional mean displacement exactly $m/s$. We will impose all thirteen positive late differences first and correct the six early differences at the end.

### Adjusting the late moments

At an excited node consider the seven real coordinates

```math
 \left(d(X-\theta_j),\ U,\ V,\ \bar U V\right),
```

where each complex entry counts twice. The limiting convex hull contains $(0,b,b,-1/6)$ in its interior. Here are the details.

* Any pair of target unit phases $u,v$ can be approached with first coordinate bounded on either side of zero. Choose $X$ so $e^{idX}=\bar u v$ with $d(X-\theta_j)$ in $[1,1+2\pi]$ or $[-1-2\pi,-1]$. Adjust $X$ by at most $\pi/(r-5)$ to set $U=u$. The change to $dX$ tends to zero, so $V\to v$. Mixing the two choices gives any first coordinate in $[-1/2,1/2]$ while approaching $(u,v,\bar u v)$.
* The convex hull of phase triples contains zero in its interior. The uniform torus average is zero, and no nonzero linear combination of their six real coordinates is identically zero, by distinct Fourier modes. A supporting hyperplane through zero would contradict this average.
* To realize $(b,b,-1/6)$ with room to vary, take a small weight $h>0$ at the interior point zero. In the rest take the pair $e^{i\gamma},e^{-i\gamma}$ in equally likely orders and multiply both by a common random unit phase. Choose $\cos(2\gamma)=-1/[6(1-h)]$ with positive $\cos\gamma$, and choose the common phase to have mean $b/[(1-h)\cos\gamma]$. Its modulus is below one for small $h$ since $|b|<a_0$. The resulting triple has the required means.

For precision, consider the joint vector of six scaled mean displacements, the twelve complex moments at $r-l,s-l$ for early dates $l$, and the complex moment at $d$. On the above bounded displacements the latter moments converge to the affine map obtained by replacing $e^{i(5-l)X}$ by $e^{i(5-l)\theta_j}$ in each group and using the limiting means. At the stated interior points the image is zero. The zero group contributes means $b,b,1$ to the two phases and their ratio, and the other six contribute $b,b,-1/6$. The map has full real row rank. For each phase the six nonzero Fourier rows restricted to the six nonzero nodes are invertible, since a vector with zero component at node zero and only its constant Fourier component left must vanish. The ratio moment and six displacements vary independently.

Consequently the limiting images contain a neighbourhood of zero. Choose finitely many images forming a simplex with zero strictly inside. Each uses finite mixtures by finite-dimensional convexity. Approximate each at the given $s$ by the construction above. For large $s$ the perturbed simplex still contains the target with six scaled means $dm/s$ and **all late moments exactly zero**. Mixing its vertices gives the desired groups. Only finitely many bounded displacement choices were needed.

### Correcting the early moments

At positive integer frequencies $l=1,\ldots,6$ the residuals $z_l=\langle e^{ilX}\rangle$ are $O(d^{-2})$. The zeroth and first Taylor terms cancel around the seven nodes because all groups have equal weight and mean displacement $m/s$. The second moments of the displacements are $O(d^{-2})$.

Set $C_0=2\sum_{l=1}^6|z_l|$. On the uniform angular grid $z=2\pi j/M$, $0\le j<M$ with integer $M>2s$, add nonnegative masses

```math
 \frac{C_0-2\operatorname{Re}\sum_{l=1}^6 z_l e^{-ilz}}{M}.
```

The grid cancels exactly the six early moments and leaves every late moment zero. Normalize by $1+C_0$. The added mass costs $o(1/s)$ in mean remainder since $s/d^2\to0$. The excited groups also cost $O(d^{-2})$ by double contact at their nodes. The zero group gives $s\langle R_7\rangle\to m$ by its weight $1/7$ and the slope seven. Thus $s(x-36/7)\to6m/\pi$.

A pure preparation with squared amplitudes given by these weights and energies $\hbar X/\Delta$ has the eight orthogonal translates. A fixed projective measurement assigns them the required labels. Taking $a$ up to $a_0$ along a diagonal sequence proves sharpness by continuity of $f$. No claim is made for intervening readings or for an imposed upper energy limit.

Run `python3 -IBS late_pair.py` and `python3 -IBS next_pair.py` here. The first verifies the coefficient and finite identities. The convex and limiting arguments are proofs above. No elapsed time, energy, placement or source coverage has been measured.
