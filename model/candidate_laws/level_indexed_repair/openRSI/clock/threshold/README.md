# Can the arrivals at 19 mark a proper clock?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Suppose that the successive receipts from 8 mark a fixed list of elapsed proper times at supported observer 19. Allow a new origin and rate in each run. Even the blank controls rule this out if 19's outgoing turns are regular on the blanks. Allowing a separate list for each matched bright and blank pair makes a weaker question. Three matched receipts then separate any positive [plane pulse][fit] from zero in the exact pilot fit. With only the surrounding turns and one common phase retained, the answer becomes an upper bound.

This compares two possible readings of the same book. The alternative in which 8 responds to traffic and 19 counts pilot cycles still fits. **No nonzero stress or gravitational response is inferred.**

## Observations

Use the [three panels and phase readings][marks]. Both registered sponsors 19 and 40 receive 600 units above reserve. The relative timing bin at 10 by receipt $54+3s$ and the first probe choice at 23 predict the tag $z$. After receipt $117+6s$ at 23, an issue to 40 followed by three receipts gives $z=1$ and the other outcomes give zero. At 19 put

$$
K=42+2s,\qquad T=82+4s.
$$

The report from 8 at receipt K gives $K-2+z$ for the latest count from 40. Count from one. Let $n_i$ be the number of outgoing triples already completed at 19 when receipt i arrives. Use the first 101 arrivals. The last, number 102, lacks a closing triple.

[Replay](read.py) with `python3 -IBS read.py` here. The script checks the 704 records against the pilot fit, with the 71,104 bracketed dates computed separately from the orders. For each of the 176 bright settings, flip the first choice or change the command to give two controls. In the further panel use its registered alternative 011 for 100. In all 352 comparisons the entire signed book of 19 agrees, though the reports can differ. In particular

$$
(n_1,n_{K-2},n_{K-1},n_K,n_{101})=(3,T-4,T-2,T,198).
$$

The six values of T are 82, 90, 94, 110, 118 and 126. The sample counts are exact for these preparations. The tag test is confined to these purchase schedules. Its use as a stress tag on a different current would need separate evidence. They give no sampling estimate for another opening.

## Blanks alone

Allow any strictly increasing list of proper times, even with unequal steps. Each blank may change its origin and positive scale. Number its turn bins by their centres $n_i$ and allow open errors of half-width w turns. The actual brackets give $w=1/2$. Read just three receipts with ordinary priority, opening and command zero and choices 000.

| Panel and schedule | 1 | 40 | 101 |
|---|---:|---:|---:|
| Even, shift 0, spacing 2 | 3 | 78 | 198 |
| Uneven, shift 11, sequence 0 | 3 | 81 | 198 |

For a shared list the dates in the second run are $A$ times the first plus a constant, $A>0$. The differences of the printed centres, second minus $A$ times first, must therefore span less than $2(1+A)w$. For $A\le1$ compare 40 with 1 to get $3+75(1-A)$. For $A\ge1$ compare 40 with 101 to get $3+120(A-1)$. Both imply **$w>3/2$**. Any two ordered marks alone admit an affine match.

This infimum is sharp across all 528 blanks. There are 14 lists. At each index take the midpoint of the smallest and largest centres. These midpoints increase strictly and are at most $3/2$ from every list. The latter construction works for any larger w. This result only uses a regular turn on each blank. It does not use a bright record or a gravitational equation.

## A separate list for each pair

Keep the [fitted timing][ties]. Let $C=4T$, $U=C-2$ and $u=t-Z$. The light flight is $0<f<2$, handling takes $2-f$, and 19 stays at $Z=f$. Its turn n starts at $4(n-1)$. In the pilot fit the marked receipt K arrives at $t=U+f$. Each bracketed receipt i is at $t=4n_i-2+f$. The replay verifies this at $f=1$. As in the [burst test](../burst/README.md), changing f leaves issues on the same even dates and arrivals between the same consecutive even dates. In units of one pilot period $x=(u-U)/4=n_i-T$ at receipt i.

Take the plane calibration along this supported clock over the whole tested interval. For this test choose **one pilot period** as full slab width. Put $a=1/2$, $p=\kappa\rho(4\omega_0)^2/2$ and $k=\sqrt p$. On a blank $F=1$. For a bright trial with $p>0$ set

$$
F(x)=
\begin{cases}
1 & x<-a,\\
\cosh(k(x+a)) & -a\le x\le a,\\
\cosh(2ka)+(x-a)k\sinh(2ka) & x>a .
\end{cases}
\quad
S(x)=\int_0^x\frac{dv}{F(v)} .
$$

Here S is proper time relative to K in the same units. The slab begins at its leading edge. Its centre already has $F(0)>1$. Stress per tag, width, support, frequency and Einstein coupling are supplied hypotheses.

If the same proper-time list applies within a pair, the bright and blank dates must agree up to a positive affine change. But the three dates $-4,-2,0$ have gaps 2 and 2 on a blank. On a bright trial the first gap is 2 and the second is strictly smaller. **No positive p works** with these exact phases. Zero works for every pair.

## What if only K is phase locked?

Weaken the test. Retain the pilot turns and the phase of K on each trial. Discard every other arrival phase. For $d=n_i-T$ use only its bracket

$$
J_d=(d-\delta,d+1-\delta),\qquad \delta=(2+f)/4.
$$

These are the two adjacent issues expressed relative to the marked ray. This calculation asks only about compatibility with the brackets. Moving the unknown dates within them need not satisfy the full flight model.

At K the two zeros agree. The proper-time lists can match up to a scale $A>0$ specific to the pair exactly when $S(J_d)$ intersects $A J_d$ for every other d. The intervals are disjoint and ordered in each book, so choices within successive intersections preserve order. For a positive bracket $(l,r)$ the constraints are $S(l)/r<A<S(r)/l$. For a negative one they are $S(r)/l<A<S(l)/r$.

Put $I(y)=\arctan(\sinh(ky))/k$. Then $-S(-v)=v-a+I(a)$ for $v\ge a$. For $x\ge a$,

$$
S(x)=I(2a)-I(a)+
\frac{\log(1+(x-a)k\tanh(2ka))}{k\sinh(2ka)}.
$$

Negative upper bounds exceed one, positive lower bounds are below one. The largest negative lower bound comes from receipt 1. The smallest positive upper bound comes from receipt 101 since $S(x+1)/x$ decreases by concavity. Writing $B=T-3$, $D=198-T$, the two extreme bounds on A are

$$
L=\frac{B+\delta-1-a+I(a)}{B+\delta},
\qquad
R=\frac{S(D+1-\delta)}{D-\delta}.
$$

We need $L<R$ and every positive lower bound below R. This is sufficient since $L<1$.

### Sharp limits for this test

Use one p across pairs. At either split below the first obstruction is $L=R$ for $T=82$. The listed upper endpoints are suprema. Zero is always feasible.

| Flight assumption | Strict enclosure of $10^9$ times the supremum of p |
|---|---:|
| Nominal $f=1$ | 372247 to 372248 |
| Any common $0<f<2$ allowed | 372674 to 372675 |

Here is how to check sharpness.

1. For $q>p$ the ratio $F_q/F_p$ is nondecreasing. The derivative of $F'_q F_p-F_q F'_p$ is $(q-p)F_q F_p$ in the slab and zero elsewhere, starting from zero. Thus $S_q(x)/S_p(x)$ for positive x is a running weighted mean of a decreasing ratio $F_p/F_q$. Its values are below the corresponding ratios on negative intervals ending at zero. Consequently $L/R$ increases strictly with p, and every positive lower bound divided by R is nondecreasing.
2. Run [bounds.py](bounds.py) with `python3 -IBS bounds.py`. At $\delta=3/4$ and at the limiting $\delta=1$ it checks the two signs of $L-R$ at the printed endpoints. At the higher endpoint it checks the five other T values and all positive lower bounds on all six panels, including unused intermediate turns. At $\delta=1$ a positive bracket starting at zero gives no upper bound. The proof uses rational enclosures for sinh and cosh by positive series with geometric tails, then alternating bounds for arctangent and log. Monotonicity extends the checks to the full interval below the crossing.
3. Let $p_*$ be the crossing for $\delta=1$. Fix it and $T=82$. On $1/2\le\delta\le1$, R increases by concavity, $R>0.98$ and $S'(117-\delta)\le S'(116)\le1/(1+116p_*)<0.96$ by the tangent formula. Hence
   $$
   \frac{dR}{d\delta}=\frac{R-S'(117-\delta)}{116-\delta}
   >\frac{0.02}{116}>\frac{1.01}{79^2}>
   \frac{1+a-I(a)}{(79+\delta)^2}=\frac{dL}{d\delta}.
   $$
   The script checks the numerical inequalities at enclosing endpoints. Every admissible split therefore fails at $p_*$ and above. For any smaller p the strict inequalities at the limit persist for a common split sufficiently near it by continuity.

The weaker experiment thus allows both a flat reading and weak pulses. A clock whose successive thresholds respond to the paid traffic need not obey even this limit. An independent elapsed-time comparison before and through K would test the missing clock identification.

[marks]: ../../phase_marks/FIVE.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
[ties]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TIES.md
