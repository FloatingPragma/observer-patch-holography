# Can the same hand lose four periods on the way through 8?

**The two frequencies exclude that reading at write 10 alone.**
The internal triplet rotation had allowed a reflected solution with
about four periods lost or gained. At each polarity this solution
misses the observed contrast phase by at least 0.29145 radians
after the measured electric correction. With a common clock for
both blocks, the difference between routes is below **0.004993
nominal periods** in magnitude at each of six comparisons in the
six-period window. Zero fits every comparison.

[Original plan](FAR_PLAN.md) · [Deliveries](far_receipts.json) ·
[Reader](dual.py) · [Intervals and witnesses](dual.json) ·
[Independent controls](test_dual.py)

## 1 · Which records constrain the two phases?

This is a retrospective comparison on the same 288 full L0 Relay
settlements as [the triplet test](TRAVEL.md) and [the electric
test](FAR_PHASE.md). On writes 2 through 7, the hand originating at
11 either stays there or visits 12, 17, 8, 17, 12 and 11. At the
final meeting $T=10$ or 12, home 5 reads the hand for the first
time. Use the two initial doublet phases 0 and $\pi$. Each positive
probability is bracketed by 12 controlled uniform inputs and the
recorded signs, to width $2^{-12}$. A single uncontrolled sign
does not determine a threshold.

Keep each cut polarity $q=-1,0,1$ and each ending separate. In each
of the six comparisons, the inputs from the detector are **four
brackets** at that polarity and ending, two per route. No rate,
phase law in $q$, or difference between routes has to transfer
between comparisons. Each active origin write has modular reference
interval $\pi/(6\ln 3)$. A nominal period here means $\pi/6$ radians
of the slow rotation.

The other input is the trip's electric phase minus the stay's,
$\Gamma$. Use the [paired meter calculation](far_phase.py) on the
delivered words and closes. Each route uses the neutral stay as
the common reference for subtracting meter errors. Subtract the
two route estimates at fixed $q$. The neutral stay has trivial
links on the extra early crossings. The electric closes and the
next opening averages agree under this integration. This assumes
matched laboratory errors, full port turns, the recorded crossings,
the calibrated electric drift and its action on the two blocks.
The phase estimate uses no hand signs or simulator link matrices.
The comparison allows $10^{-9}$ per route in electric radians
and per probability endpoint.

## 2a · How the second frequency distinguishes a reflection

Write $a=(5-\sqrt5)/10$, $b=1-a$, $\omega=\pi/6$,
$\rho=(3+\sqrt5)/2$. On the [calibrated projection](RATE.md)
the triplet contributes $A(x)=a+b e^{-ix}$. For either route
form $S=P_0+P_\pi$ and $X=P_0-P_\pi$. The two signs of the
unmeasured quadrature must both be kept.

$$
\cos x=5S-4,\qquad
z=X\pm i\sqrt{2S-1-X^2},\qquad
\arg z=\pm\arccos(X/\sqrt{2S-1}).
$$

Assume a single elapsed rotation drives both blocks with frequency
ratio $\rho$. An unknown starting triplet angle and an unknown
relative phase may be common to the two routes. The odd detector
then gives $z=-i\overline{A(x)}e^{i(\phi-\rho x)}$, where the
change of $\phi$ between routes is $\Gamma$. With subscripts
$s,t$ for stay and trip, define $d=(x_s-x_t)/\omega$ and

$$
 F(v)=\rho\omega v+\arg A(\omega v).
$$

Use signed principal lifts $s_0,t_0$ in nominal periods for the
two triplet angles. Then for some integers $k,n$,

$$
\begin{aligned}
d&=s_0-t_0+12k,\\
\arg z_t-\arg z_s-\Gamma-2\pi\rho k-2\pi n
  &= F(s_0)-F(t_0).
\end{aligned}
$$

The contrast angles and triplet lifts supply 16 sign combinations.
For these measurements both triplet cosines are positive and
$|s_0|+|t_0|<6$. Thus $k=0$ suffices on $[-6,6]$, and
$-4\le k\le4$ covers the extended range $[-48,48]$.
For each branch take the phase residual divided by $2\pi$,
round its low endpoint down and high endpoint up, and test every
integer $n$ between them. Reject equality only if the interval
excludes zero after subtraction. The smallest absolute mismatch
over these integers also bounds the additional unmeasured phase
needed to rescue a rejected branch, if the rest of the apparatus
and the two angular rates stay fixed.

The right side can be bounded more tightly near equal angles.
On the principal interval $|\omega v|<\pi/2$,

$$
 F'(v)=\omega\left[\rho-
 \frac{b(b+a c)}{a^2+b^2+2ab c}\right],\qquad c=\cos(\omega v).
$$

This derivative is positive and increases as a function of $c$,
since $b>a>0$. Use the smaller of the two lower cosine bounds and
one to enclose the derivative throughout the connecting segment.
Divide the left side of the phase equation by this interval, then
intersect with $s_0-t_0$ before adding $12k$. The [reader](dual.py)
uses 128-bit Arb enclosures. The intervals below round out.

| Final write | Cut | Allowed stay minus trip within ±6 periods | Minimum extra phase for the four-period branch |
| --- | ---: | --- | ---: |
| 10 | −1 | [−0.000719, +0.000898] | 0.29145 rad |
| 10 | 0 | [−0.002655, +0.002212] | 1.04133 rad |
| 10 | +1 | [−0.004756, +0.004330] | 1.79753 rad |
| 12 | −1 | [−0.004737, +0.003088] | Already excluded by the triplet |
| 12 | 0 | [−0.000954, +0.002089] | Already excluded by the triplet |
| 12 | +1 | [−0.004993, −0.002898] or [−0.001159, +0.000936] | Already excluded by the triplet |

At $T=10$ the extra search through ±48 adds no interval. At $T=12$
it leaves additional possible intervals near +23.93 at negative
polarity and +24.10 and +35.88 in the neutral comparison. Retain
these as outer bounds. This finite test cannot infer uniqueness
at arbitrarily large windings from [irrationality of the frequency
ratio](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean).

**A positive check.** Each row has a separate verified example at
zero difference with $x_s=x_t=T\pi/6$. The JSON gives the starting
contrast angle $\arg z_s$ for each. Rotate by the electric interval
$\Gamma$ and compute both pairs of probabilities. All four land
strictly inside the original unpadded brackets. These are fitted
compatibility witnesses. The exclusion calculation uses no such
phase choice.

**Sensitivity.** Analytic instrument controls with known differences
of +0.27, ±4, ±12, +24 and −36 periods retain the injected value
and exclude zero. The four-period and multiple-of-twelve controls
all admit zero on the triplet alone. Changing the electric calibration
by 0.32 radians in the +4 example removes the entire six-period
solution. These are checks of the inverse calculation, separate
from the actual settlements.

## 2b · What is still conditional?

The two rotations are on the same transported hand. A change in the
doublet rate can be hidden by an unmeasured relative phase. A change
inside the triplet may mimic a clock change. The instrument assumes
the block weights, analyser, coherence, turn sequence and electric
coupling remain calibrated. The two endings are separate experiments
and their likelihoods have not been multiplied.

If the hand measures proper duration, all timing outside the matched
six-period window cancels, and the lapse never exceeds the wall
value, the [two-leg inequality](ReturnBound.lean) gives a one-way
optical distance below 0.12237 periods at each ending. The
[earlier optical interpretation](PATCH.md) requires much more.
The second frequency narrows the possible clock correction under
the stated calibration. It supplies no independent physical
placement of the hand, light speed or source of gravity.
