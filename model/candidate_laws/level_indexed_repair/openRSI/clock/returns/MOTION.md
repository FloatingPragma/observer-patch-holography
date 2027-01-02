# An accelerometer prediction without calibrating 8's payment clock

**2a and 2b · OW-27 · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Suppose supported 19 and 21 each have regular proper intervals between receipts. Call 19's period P. Let L be the initial separation from 19 to 21 by independently calibrated radar. On the positive plane history specified below, if $L/P\ge167/1000$, observer 8 must accumulate **more than 0.05131** in integrated proper acceleration, counting any kicks and using light speed one. The comparison runs from 8's reply for the second receipt at 19 to its reply for the last. All 496 selected settings obey the same implication.

This bound allows arbitrary initial velocity, bearing, handling delays and later forces. The [signed-entry test](IMPULSE.md) asks a different question. Here we require no time per entry or comparison of time units at 8. We still need the proper periods at 19 and 21, a confirmed history of the field and a range measurement. In ordinary units compare the integral of the accelerometer magnitude over proper time divided by light speed, and use light travel time for length. The [earlier range test](CORRIDOR.md) gives the lower bound on exposure. The new step converts that exposure into a reading even when 8 can accelerate.

## Three replies

Let $t_i$ denote 19's proper reading on receipt i, and N its final receipt index. A reply for receipt $i+1$ at 19 is **bracketed** if its issue at 8 follows a registration from 19 sent after receipt i. Receipt $i+1$ is the registration of this very reply. Using the [selection on paths through 8](CORRIDOR.md#three-transfers-through-8), the [replay](motion.py) finds three such brackets with indices
$$
 1,\qquad j=67,\qquad N-1 .
$$
Thus the three issues occur in order on 8. The numbers are receipt indices on 19, distinct from indices of triples sent by 19. The common middle index was chosen after examining the bracket lengths. Reserve the actual acceleration reading.

Use the plane $ds^2=F(u)^{-2}(-du\,dv+dX^2)$ with X the transverse pair and F positive, nondecreasing and continuously differentiable. Let 19 be at the spatial origin. On its clock set $U=u=v$, $V=J(U)$, where $J'=1/F^2$. Then $\dot U=F,\dot V=1/F$. Allow unequal receipt intervals for now. Put
$$
 C=\frac{U_{j+1}-U_1}{V_j-V_2},\qquad
 B=\frac{U_{N-1}-U_{j+1}}{V_N-V_j}.
$$

For any constant transverse vector h, let
$$
 W=\frac{v-2h\cdot X+|h|^2u}{1+|h|^2}.
$$
Both u and W are nondecreasing on future causal paths. For $du>0$ the numerator increases by at least $|dX-h\,du|^2/du$. For $du=0$ only v can increase. At 19, $W=U$. Each issue at 8 therefore has W between the two endpoint values of U and J between the two endpoint values of V. On 8 the mean of $dW/dJ$ on the first span is at most C, and on the second span it is at least B. The spans meet at the middle issue. Their J lengths are positive.

## What acceleration can change

Let $\sigma$ be proper time on 8, T its unit velocity and a its proper acceleration. Set $p=dJ/d\sigma>0$, $w=dX/du$. Timelike normalization gives
$$
 (1+|h|^2)\frac{dW}{dJ}=\frac1{p^2}+F^2|w-h|^2.
$$
For free motion p and w are constant. For general piecewise smooth motion,
$$
 \left|\frac{d\log p}{d\sigma}\right|\le |a|,\qquad
 \left|\frac{dw}{d\sigma}\right|\le\frac{|a|}{pF}.
$$

The [first inequality](IMPULSE.md#from-causal-comparisons-to-a-change-of-velocity) follows from $p=-2\partial_v\cdot T$. For the second, take any transverse unit vector z. The Killing fields $\partial_z$ and $\partial_v$ have contractions with T equal to $p z\cdot w$ and $-p/2$. Differentiate the two contractions separately. Then $p z\cdot dw/d\sigma=(\partial_z+2(z\cdot w)\partial_v)\cdot a$. The vector in parentheses is orthogonal to T with norm $1/F$. Take the supremum over z.

Write $A_{ts}$ for accumulated $\int|a|\,d\sigma$ on 8 from event t to event s. Include any finite sequence of instantaneous kicks by adding the relative rapidity at each kick. Equivalently, join the two unit velocities at that event by the shortest arc on the future unit hyperboloid. The same derivative estimates hold along the arc by differentiating with respect to its length at fixed F. The arc adds no W or J span.

Choose **one** $h=w(e)$, where e is the last reply issue. This is a proof choice, with no observation of the final velocity required. For t in the first span and s in the second, monotonicity of F gives
$$
 F_s |w_s-h|\le \int_s^e \frac{dA}{p}
 \le \frac{\exp(A_{se})-1}{p_s}.
$$
Thus with $D=dW/dJ$,
$$
 \frac{D_s}{D_t}\le
 \exp(2A_{ts})\left[1+\big(\exp(A_{se})-1\big)^2\right]
 \le\exp(2A_{te}).
$$

The last step uses $1+(x-1)^2\le x^2$ for $x\ge1$. Average over the two spans with their respective J measures. With A the cost between the first and last selected issues on 8, this proves
$$
 \boxed{ A\ \ge\ \max(0,\tfrac12\log(B/C)). }
$$

The factor of two in the **log rate ratio** is attainable. In a flat region start at rest and give an axial kick of rapidity a in the positive longitudinal direction between spans. Then $h=0$, p drops from 1 to $e^{-a}$ and D rises by $e^{2a}$. The brackets can lose information. We make no claim of optimality for the bound after replacing the actual spans by their brackets.

## How to measure the range independently

In a flat interval ending before receipt k, let 19 emit two direct ranging pulses at local readings $a_1,a_2$. Let 21 mark both **first arrivals** at $b_1,b_2$ and the actual reply emissions at $c_1,c_2$. Let 19 date both first returns at $d_1,d_2$. Under early rest and fixed direct light time the conversion from 21's duration units to 19's is $\lambda=(a_2-a_1)/(b_2-b_1)$. In 19's units each trial must give
$
 2L=d_i-a_i-\lambda(c_i-b_i).
$
Vary the turnaround at 21 and check both results. No synchronization is needed. Subtract the measured turnaround including local processing. A detector that records only a later credit with a repeatable hidden delay could give the same conversion and the same overestimate of L twice. Independently bound that delay, the emission lags and the return detector lag before using a lower bound on L. The pulses must leave the tested transfers unchanged. These pulses are additional apparatus.

## How much exposure the range requires

Use [three paths between 19 and 21](CORRIDOR.md#eliminate-the-other-clock) on the same setting. Take the receipt period P at 19 as unit, so its receipt dates are integers. Assume regular proper receipts at 21 with unknown period and phase. Let k be the central index at 19 selected by those paths. Assume $F=1$ through k and $q(t)=\log F(U(t))$ convex and nondecreasing thereafter. This follows for the [nonnegative supported Einstein contraction](CORRIDOR.md#a-lower-bound-from-the-early-receipts) with early flatness and the indicated regularity.

Put $E=q(k+1)$ and $\eta=e^E-1$. The elementary bound from the three paths is $e^E\ge6L/P$. Keeping track of **when** the paths must fit gives more. For $L/P\ge167/1000$, scale both required one-way phase distances down proportionally to their values at $L/P=167/1000$, keeping direction. This only relaxes the constraints. Write a and b for these scaled forward and reverse lengths in units of P, so $a,b\ge0$ and $a+b=167/500$.

Let $f$ be the time after k needed for u to advance by a, and $g$ the time looking back from $k+1$ for an increment of b. The reverse path ending at $k-1$ requires b units because it is flat. The earlier elimination of the clock at 21 gives $3f+b+2g\le1$. Convexity gives $1\le F(U(k+s))\le1+\eta s$ on $0\le s\le1$. Integrating on $[0,f]$ and $[1-g,1]$ gives
$$
 a-f\le\eta f^2/2\le\eta a^2/2,\qquad
 b-g\le\eta(g-g^2/2)\le\eta(b-b^2/2).
$$
Here $g\le b<1$. Therefore
$$
 1/500=3(a+b)-1\le\eta(3a^2/2+2b-b^2).
$$
At fixed sum the parenthesis is convex in b. Its larger endpoint value is $139111/250000$ at $b=167/500$. Thus $E\ge\log(139611/139111)$, independently of direction.

Alternatively an independently calibrated lower bound on E suffices without 21 or L. With $q(k)=q'(k)=0$ and time measured in periods, use
$$
 E=\frac{P^2}{2}\int_k^{k+1}(k+1-t)G_{19}(t)\,dt .
$$
Use a [certified stress response](RADAR.md#the-independent-source-prediction) on the same history if replacing $G_{19}$ with a measured matter source.

## From exposure to the accelerometer

Let $x=\log r$ be a lower bound for E. Use $r=139611/139111$ for the stated range or, for a second example, $r=501/500$ for a weaker measured exposure.

A lower bound for $B/C$ follows by using $q_0(t)=x(t-k)_+$. Indeed $\delta=q-q_0$ is at most $\delta(k+1)$ through $k+1$ by convexity and $\delta(k+1)\ge0$. After that time it is nondecreasing by the secant slope bound. The ratio of U increments in $B/C$ compares the later interval $[j+1,N-1]$ to the earlier one $[1,j+1]$. Since $j>k+1$, the extra factor $e^\delta$ on the later interval is everywhere at least its largest value on the earlier one. The ratio of V increments compares $[2,j]$ to $[j,N]$ with the factor $e^{-\delta}$, giving the same conclusion.

For the lower profile, integration gives
$$
 \frac BC\ \ge\
 \frac{r^{N-1-k}-r^{j+1-k}}{r^{k-j}-r^{k-N}}
 \frac{(k-2)x+1-r^{k-j}}{(k-1)x+r^{j+1-k}-1}.
$$
The [exact replay](motion.py) bounds x by the alternating logarithm series through terms four and five. For every one of the ten $(k,N)$ groups the lower ratio y is above one, and
$$
 A\ge\tfrac12\log y\ge(y-1)/(y+1)>0.05131.
$$
The smallest certified value is at $(56,101)$. For $(22,102)$ the same test gives more than 0.12269. With just the weaker exposure the uniform bound is more than 0.00846. The flat constant profile alone gives $B/C<1$ and forces no motion by this test. It cannot also fit the specified large range under the regular-clock hypotheses.

Run **python3 -IBS motion.py** here. Of the 992 settings, 496 have the selected early paths. The other 496 have no range verdict from this selection. Six of twelve [separate grant controls](CORRIDOR.md#three-transfers-through-8) retain the comparison. The threshold is a proposed reading. Neither the range nor the acceleration was measured. With uncertain dates or field estimates take the smallest bound over all compatible calibrations. Compare with the integrated magnitude including any unresolved impulses. A smaller certified upper reading excludes the joint premises.
