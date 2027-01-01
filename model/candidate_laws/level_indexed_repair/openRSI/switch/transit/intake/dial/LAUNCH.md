# One clock at 233 makes different predictions at 110

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 233 receives and issues the same eleven payments in two trials. Suppose its own book determines the ratios of the elapsed times between its intake closes. Can an independent three-level clock keep the receipt count modulo three at every close in both trials?

**Yes, with a sharp cost.** The frequency span must reach $7/15$ turns per local reference round. At that minimum, the late return ratio at 110 is below $12/7$ on A and above $20/7$ on B. A [second clock at 5](README.md#the-last-three-readings-test-the-calibration) predicts a ratio of two on A. Keeping that answer raises the minimum span at 233 to $13/15$ and forces the ratio on B above $50/13$. This leaves only the upper $1/26$ of its original range.

[Preparation](../CLOCK.md#what-was-measured) · [Four-date bounds](RECTANGLE.md) · [Delay certificates](launch.csv) · [Exact replay](launch.py)

## What the clock has to do

Use moved A and B after 18's credit 57 at both priorities of 27. Keep the [expanded comparison](EDGE.md) with positive repeatable directed delays within each trial, strict order and a constant scale per observer. Use $[a,b]_u$ for the interval between intake closes on $u$'s clock. Observer 233 counts from the cut and 110 uses lifetime credits. Express 233's durations in units of $[3,5]_{233}/10$. The payment equations identify this unit with $R=[21,22]_{110}$ in comparable units.

Start at 233's close 2 with one of three launch labels. At closes 2 through 6 the required answers are the label plus $0,1,2,3,4$ modulo three. For each stopping point use a separate copy, one fixed measurement and perfect success on all three launches. The clock is three-dimensional in total and runs by one continuous unitary group. It receives no further inputs. Its span $\beta$ is the largest generator frequency minus the smallest in turns per $R$.

**Additional premise.** Ask for the same four normalized gaps on both trials. Local origins can differ. Equal signed payment words need not give equal elapsed readings. This is a test of the proposal that those words suffice here. The [native dial](HAND.md) advances on receipt and needs no such assumption.

Write the four gaps in order as $(P,K,10-K,Q)$. Keeping the middle stop at 233's receipt 4 splits the ten rounds. At 110 put
$$
\alpha=[29,30]_{110}/R=1+z,\qquad
\gamma=[28,29]_{110}/R.
$$
On B put $s=\gamma-36$. Use separate $z$ for each trial. The exact answers at the two minima are

| Extra requirement | Least $\beta$ | Gaps at 233 | $\alpha$ on A | Joint range on B |
|---|---|---|---|---|
| None | $7/15$ | $(170,50,20,650)/7$ | $(0,12/7)$ | $\alpha+\gamma>37+20/7$ |
| $\alpha=2$ on A | $13/15$ | $(320,80,50,1220)/13$ | $2$ | $\alpha+\gamma>37+50/13$ |

On B intersect each inequality with $0<\alpha<4,\ 34<\gamma<37$. Each of the two regions is sharp. In the first row the clock at 5 can still run at its early minimum dimension if it is allowed the [fast rotations](README.md#the-last-three-readings-test-the-calibration) giving $z=1/(1315+5698j)$ on A.

## A direct test on one clock

At 233 the signed entries from close 2 through close 3 and from close 5 through close 6 are identical. Each time 233 receives from 186, pays 284 and receives from 186. The credit dial also gives the same starting and ending sectors. Yet their duration ratio $Q/P$ must satisfy

$$
\frac{18}{5}<\frac QP<\frac{49}{11}\ \text{on A},\qquad
\frac{83}{25}<\frac QP<\frac{94}{23}\ \text{on B}.
$$

These bounds need only the [four-date comparison](RECTANGLE.md), even without agreement across trials or a three-level clock. On A the limiting values of $(P,Q)$ are $(25,90)$ and $(22,98)$. On B they are $(25,83)$ and $(23,94)$. The four-date inequalities approach all four limits. A fixed duration assigned to the three signed entries would give one. A reader with more memory can tell the occurrences apart. Immediately before the first triple it received from 186. Immediately before the second it paid 186. That distinction alone gives no duration.

**To distinguish the two minimum clocks**, record the fraction $[3,4]_{233}/[3,5]_{233}$ of the middle interval. The table predicts $5/7$ and $8/13$. Absolute error at most 0.04 in this fraction gives disjoint bands since the separation is $9/91$. The control below predicts $2/7$ on A and $5/7$ on B. This is an independent duration test. A sector reading alone cannot tell how many turns elapsed.

## Why the middle stop matters

Use $g_u(a,b)=[a,b]_u/R$, $r_{uv}=(d_{uv}+d_{vu})/R$ and $H=g_{149}(12,13)$. The [four-date test](RECTANGLE.md#why-the-inequalities-are-necessary) gives $0<w=25-P<H<4$, with $w<2$ on B. It gives $Q=91+z+H$ on A and $Q=86+z+s+H$ on B, with $s<1$ and $z<3$. Thus on the two trials together
$$
23<P<25,\qquad 90+w<Q<94.
$$
If $z=1$ on A the lower bound on $Q$ rises to $92+w$.

The additional stop gives two identities on **each** trial. The replay reduces the path differences against the recorded payment equations.

$$
\begin{aligned}
K-1-z &= g_{56}(26,27)+g_{83}(21,22)+r_{184,231}+r_{231,280}+r_{233,280}, \\
6+H-K &= g_{112}(28,29)+r_{186,233}.
\end{aligned}
$$

Every term on the right is positive. Using the lower bound on B and the upper bound on A gives
$$
Q-90<K<Q-84.
$$
For $z=1$ on A the upper bound tightens to $Q-86$. In particular the first row's $Q$ would require $K>20/7$ on B and $K<48/7$ for $z=1$ on A.

**Control.** On A alone the same $P,Q$ in that row allow $K=20/7$ and $z=1$. Interchange 233's middle two gaps on A and keep B as in the first row. Both clocks give the required sectors at every stop, with span $7/15$. They disagree on the time of receipt 4 relative to receipts 3 and 5. The replay checks a strict assignment for this control. Dropping agreement on that single stop removes the higher cost.

## Why an arbitrary three-level clock obeys the bound

At the first stop the three labels are perfectly distinguishable. Their supports are orthogonal because each lies in the eigenvalue-one space of its own measurement effect and the kernels of the other two. In three dimensions each support is a single line, which also fixes the line for every later occurrence of that answer.

Each gap therefore advances the three lines by one cyclic step, up to phases. The four unitaries commute. The quotient of any two is diagonal on the three lines and commutes with the cycle, hence is scalar. The cube of each step is scalar too.

The times of scalar evolution form a closed additive subgroup of the real line containing three times the first gap. This subgroup is proper since a step changes the answer. It is $T\mathbb Z$ for a positive period $T$ in round units. Thus all four gaps are positive integer multiples of $T/3$. Their four multipliers have one common nonzero residue modulo three.

The generator has three distinct frequencies since a cyclic step with phases has three distinct eigenvalues. Frequency differences are integers divided by $T$. This gives $\beta\ge2/T$. Let $m$ be the sum of the two middle multipliers. Since their durations sum to ten, $T=30/m$ and $\beta\ge m/15$.

Write the four multipliers as $(a,i,m-i,b)$. Their residue is $-m$ modulo three. Apply the bounds above with $P=10a/m$, $K=10i/m$, $Q=10b/m$.

* For $1\le m\le12$, the bounds on $P,Q$ leave only $(m,a,b)=(7,17,65)$. This gives $i=2$ or $5$. The strict lower bound on $K$ rules out 2. The upper bound with $z=1$ on A also rules out 5.
* With $z=1$ on A and $m=13$ the only pair is $(a,b)=(32,122)$. The bounds on $K$ leave only $i=8$.

The enumeration checks all $0<a<3m$, $0<b<10m$ and $0<i<m$ of the required residue. Both remaining lists have every multiplier congruent to two. Take the three Fourier label vectors with components $\exp(2\pi i j a'/3)/\sqrt3$ for label $a'$ and $j=0,1,2$. Frequencies $-j/T$ advance the label by one at each gap and achieve the lower bound. This gives a single clock and measurement for the paired trials.

## How to check that the times fit all the payments

At $m=7$ the upper identity on A yields $z<Q-K-85=5/7$. The [certificate](launch.csv) gives weak assignments at $z=-1,5/7$ and a strict assignment at $z=0$. At $m=13$ it gives a strict assignment at $z=1$. On B the inequality $z+s>Q-90$ cuts the original rectangle to the triangle in the table. For each $m$ the certificate supplies its three weak vertices and one strict interior point. Taking convex combinations with positive weight on the strict point gives every interior point, preserving the four prescribed intervals. The two purchases can have different contact delays.

Run `python3 -IBS rectangle.py` and `python3 -IBS launch.py` in this directory. The latter checks both archive digests, the common signed word, the additional identities, the enumeration and 13 assignments at each priority. In the CSV, divide the middle, $z$ and $s$ columns by the divisor to get $K,z,s$ after mixing. Ignore $s$ on A. Unlisted directed prices equal the unit column. First construct weak dates from those prices, checking all orders and equalities. For a positive share column $N$, mix in $1/N$ of the strict equal-price control after normalizing both to the same round. A zero indicates a weak endpoint. Only exact rational comparisons enter the replay.

The test is conditional on the chosen clock, its isolation, exact sector recovery and agreement of the normalized gaps at 233. Neither the frequency span nor the elapsed gaps have been measured. A discrepancy can reject the combined calibration. No physical synchronization or global clock is required.
