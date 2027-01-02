# Can 40 use a random stop without knowing the eight durations?

**2a and 2b · OW-26/27 calibration · opening 1486, 104 contrast funded at 10.** On each trial select one of eight intervals with probability 1/8. Stop uniformly **within that interval** on fresh matched copies. At 10 read and ignore the balance parity on one copy, leaving the other alone. Compare the two immediate mean energies in the same units. If reading parity does not raise the pooled mean, observer 40 can price all eight flips **without knowing their relative durations or bounding the number of switches**.

Under the [pilot, source and spherical conditions](FALL.md#the-physical-premises) and the detector and coverage conditions below, 40's time T from receipt 1 to 22 predicts the initial inward acceleration g of a probe released from rest at 19. Use light speed one and $\ell^2=G\hbar$.

| Interior stopping rule, equal interval lottery | $T/\ell$ | $gT^3/\ell^2$ |
|---|---:|---:|
| Uniform in each interval | > 32.8 | ≥ 7,056 |
| Density varies by at most a factor of four within each interval, with an instantaneous energy ceiling | > 29.3 | ≥ 5,644.8 |

These tests use the signed records and uniform **choice of interval**, which differs from uniform sampling across their union. They require an independently calibrated way to sample interiors, repeatable endpoints, an energy comparison, optical readings and physical source coverage. A random choice of issue number does not implement the test. The service commits the whole visit. It supplies no intermediate stop at which to test a coherent change of parity.

## Which records?

Use the [eight bracketed flips](RESETS.md#from-signed-records-to-the-one-bit-test) on both priorities, 72 histories each. At 10 keep the two completed services ending at local entries k−3 and k for
$$
 k=21,48,75,98,117,125,148,175.
$$
Between receipts 1, 4, 7, 10, 13, 16, 19, 22 at 40 these pairs occupy disjoint interiors in seven round trips. The odd bit changes by $+1,-1,+1,-1,+1,+1,-1,+1$. The absolute changes add to eight, while the signed changes add to two. [Replay](sampling.py) reconstructs the correspondence. The durations of the pairs can all differ.

For a proposed experiment identify each interval from the signed books and locate the two endpoints on an independent clock on repeat copies. A separate unknown affine conversion on each interval cancels in the fractional stop position. The apparatus must be able to stop the copy at the selected fraction without changing its earlier evolution. Mark the selection rule in advance and retain all outcomes. Use the same distribution of positions in the two arms. If a chosen stop requires predicting a future endpoint, establish reproducible dates on undisturbed repeats first. Identification of the interval by its payments alone provides no timing accuracy.

## What the energy comparison buys

Let P denote odd and $J=I-2P$. Use one fixed projector per pair. The evolution within each pair is unitary, possibly with time-dependent control. Write H for its positive generator in the stationary time units of 40 after a common subtraction. More generally H may be a positive covered part if the rest of the generator commutes with P. With $p=\langle P\rangle$ put
$$
 E=\langle H\rangle,\quad R=\langle JHJ\rangle,\quad D=(E+R)/2 .
$$
D is the energy after a nonselective Lüders reading, since that operation averages the identity and conjugation by J. The measured energy difference must be D−E. A commuting remainder contributes zero to both the difference and the parity rate. Omitting an arbitrary remote coupling is unsafe. Use matched meters with one positive relative gain across intervals and a shared zero between arms. For the sign alone a common unknown scale and offset cancel.

The commutator gives $\hbar|\dot p|=|\operatorname{Im}\langle HJ\rangle|\le\sqrt{ER}$ by Cauchy–Schwarz. Let $\tau_i$ be the duration of interval i and $d_i$ a lower bound on the absolute change of p. Certain answers give $d_i=1$. Error at most $\epsilon_i$ at each endpoint gives $d_i=1-2\epsilon_i$ for $\epsilon_i\le1/2$.

Select interval i with positive probability $q_i$, then a position $x\in[0,1]$ of density $w_i(x)$ in fractional elapsed time. Write
$$
 K_i^2=\int_0^1\frac{dx}{w_i(x)},\qquad \int_0^1 w_i(x)\,dx=1 .
$$
Initially assume $E\le E_*$ pointwise, with positive $E_*$ common to all intervals. A nonpositive pooled mean D−E gives
$$
 \sum_i q_i\int_0^1 w_i R_i\,dx\le
 \sum_i q_i\int_0^1 w_i E_i\,dx\le E_* .
$$
In each interval
$$
 \frac{\hbar d_i}{\tau_i}
 \le \int_0^1\sqrt{E_i R_i}\,dx
 \le \sqrt{E_* K_i^2\int_0^1w_i R_i\,dx}.
$$
**When $w_i=1$ a ceiling just on each interval's time-mean E suffices** for both inequalities. The same proof works when the drive and energy vary from one interval to another.

Consequently $\sum q_i d_i^2/(K_i^2\tau_i^2)\le E_*^2/\hbar^2$. Applying Hölder to the cube roots of those terms times $\tau_i^{2/3}$ gives
$$
 \boxed{\displaystyle
 \sum_i\tau_i\ge\frac{\hbar}{E_*}F,\qquad
 F=\left[\sum_i(q_i d_i^2/K_i^2)^{1/3}\right]^{3/2}.}
$$
For equal quality and uniform interior sampling, a uniform interval lottery gives the full sum of the changes. For unequal known qualities the best lottery has $q_i$ proportional to $d_i/K_i$, giving $F=\sum_i d_i/K_i$ by Hölder. Intervals with zero certified change may be omitted. A measured positive upper error on the pooled difference must be included. For example, a certified upper bound $\delta E_*$ on D−E after averaging, $\delta\ge0$, divides F by $\sqrt{1+2\delta}$. A sample mean without a bound on its error cannot certify a population sign.

### How much bias is tolerable?

If $0<m\le w_i\le M$ on one interval then $w_i+mM/w_i\le m+M$. After integration,
$$
 K_i^2\le (m+M-1)/(mM)\le (m+M)^2/(4mM).
$$
The last step is $(m+M-2)^2\ge0$. Thus a ratio cap $M/m\le\kappa$ costs at most a factor $2\sqrt\kappa/(1+\kappa)$ in F, attained for equal lengths at densities $2/(1+\kappa)$ and $2\kappa/(1+\kappa)$. Each interval may have a different pair of bounds. With $\kappa=4$ the two extremal densities are 0.4 and 1.6, giving $F=32/5$ for the eight exact flips.

If the stop misses an open subinterval in each pair, a controller can perform the whole change there with arbitrarily small mean-energy action by [many small rotations](RESETS.md#sharp-action-for-a-bounded-number-of-switches). Set H to zero at all sampled positions. The comparison then gives equality on both arms. Even a large finite set of fixed interior dates permits this control.

## When only the interval means are covered

There is also a robust lottery for interval-mean ceilings with **known density bounds** $m_i\le w_i\le M_i$, $m_i>0$. Set
$$
 S_i=m_i+M_i,\qquad c_i=\frac{2d_i\sqrt{m_iM_i}}{S_i}.
$$
Choose interval probabilities proportional to $c_i/S_i$. Then
$$
 \sum_i\tau_i\ge(\hbar/E_*)\sum_i c_i.
$$
Thus the second numerical row also holds for interval-mean ceilings when all eight densities lie in the common range $[0.4,1.6]$. With only a separate ratio cap per interval the unknown sums $S_i$ need not coincide.

For the proof, use normalized x and set
$$
 a_i=\frac{2m_iM_i}{S_i E_*}\int E_i/w_i,\quad
 b_i=\frac{2}{S_i E_*}\int w_i E_i,\quad
 r_i=\frac{2}{S_i E_*}\int w_i R_i .
$$
The pointwise density inequality multiplied by $E_i$ gives $a_i+b_i\le2$. The sign test gives $\sum c_i r_i\le\sum c_i b_i$. Cauchy within one interval gives $\hbar c_i/(\tau_i E_*)\le\sqrt{a_i r_i}$. Consequently
$$
 \frac{\hbar}{E_*}\sum_i c_i^2/\tau_i
 \le\sum_i c_i\sqrt{a_i r_i}
 \le\tfrac12\sum_i c_i(a_i+r_i)\le\sum_i c_i .
$$
One more Cauchy inequality proves the claim. With common bounds and equal changes the lottery is uniform. For the symmetric two-density example the constant-energy construction below already reaches the limiting price. Thus an unknown rate distortion can cost the full stated factor even with a per-instant ceiling.

**Why the sum of the bounds matters.** Take two intervals, each with a density ratio of four. Let the low and high density pairs be $(1/3,4/3)$ and $(2/3,8/3)$, each used for the fractions that make its time mean one. Use units $E_*=\hbar=1$. Put half the integrated E of each interval in each density region by adjusting the energy levels so $\int_0^1 E_i\,dx=1$. Set
$$
 u_1=9/8,\quad u_2=37/40,\quad R_i=E_i m_iM_i u_i^2/w_i^2.
$$
Then $\int w_i E_i=S_i/2$, $\int w_i R_i=u_i^2 S_i/2$. Equal interval probabilities pass the sign test strictly since $u_1^2+2u_2^2<3$. Saturating the rate gives exact flips in limiting durations $4/(5u_i)$ whose sum is **less than 8/5**. These profiles use the construction below with b replaced by $\sqrt{m_iM_i}u_i/w_i$ and rate $|\dot p|=E_i b$. Use the same shrinking endpoint caps at unit energy, so the mean ceiling holds and the strict inequalities persist. For these bounds the robust lottery instead chooses probabilities 2/3 and 1/3. It retains the full 8/5 guarantee. Repeating the example four times shows the same distinction for eight flips.

## Is the loss sharp?

For the idealized detector task with a pointwise ceiling it is sharp as an infimum, already for positive bounded piecewise constant densities. Choose durations proportional to $(q_i d_i^2/K_i^2)^{1/3}$, scaled to equality in the bound. On an interval choose the monotone probability path with
$$
 |dp/dx|=d_i/(K_i^2 w_i(x)).
$$
Use $E=E_*$ and $R=\hbar^2|\dot p|^2/E_*$. These values saturate both Cauchy inequalities and the pooled test. A two-level realization on the interior follows.

For an increasing transition use amplitudes $e^{i\phi_0}\cos\theta,e^{i\phi_1}\sin\theta$ with $p=\sin^2\theta$. In the basis carrying the two instantaneous component phases, prescribe
$$
 b=\hbar\dot p/E_*,\quad a=(1/b+b)/2,\quad v=(1/b-b)/2,\qquad
 H=\hbar\dot\theta
 \begin{pmatrix}
 a\tan\theta&v-i\\ v+i&a\cot\theta
 \end{pmatrix}.
$$
This is the matrix of H expressed in that basis, before any rotating-frame correction. Its determinant is zero and its diagonal positive. Use phase rates $-\dot\theta\tan\theta/b$ and $-\dot\theta\cot\theta/b$ respectively. Direct substitution gives the Schrödinger equation and $E=\hbar\dot p/b$, $R=\hbar\dot p\,b$. Exchange the labels for a decreasing transition. The phases can be programmed in advance.

For exact endpoints the displayed generator can be singular. Enlarge the durations by any factor above one and recompute b. The pooled sign now has strict slack. Trim the interior path at angles $\gamma$ and $\pi/2-\gamma$ where necessary. Complete each missing angle with physical generator $E_*\begin{pmatrix}1&-i\\i&1\end{pmatrix}$ in the component phases at the join, using a constant relative phase during the cap. It takes time $\hbar\gamma/E_*$ and gives $E=R=E_*$. Remaining overall phase is immaterial. For fixed positive $\gamma$ the generators are bounded. As $\gamma$ tends to zero the lengths and integrated readings converge to the enlarged construction, even with the finite density jumps at fixed fractional positions. The strict slack covers the change. Let the enlargement tend to one. This shows sharpness for the stated control class, without assuming that a physical controller realizes these schedules for free.

## What 19 can check

Use the [same geometry and mass coverage](FALL.md#the-time-spent-crossing-the-band) as for the seven-return bound. Let $E_*=Z/G$ in 40's units, with Z the mass length divided by 40's lapse and D hereafter denoting one radial light crossing. Sum only disjoint time. With the tangential pilot and $j=7$,
$$
 T\ge2jD+F\ell^2/Z,\quad T^2>8j(2.411)F\ell^2,\quad gT^3\ge18j^2F\ell^2.
$$
This gives the two rows above. The conclusion is conditional on coverage in those same units and the physical calibration of the experiment. It requires no equal durations per issue or between intervals. A separate energy source in an uncontrolled noncommuting drive can invalidate it.

Run **python3 -IBS sampling.py** here. The [replay](sampling.py) checks the records, both extreme densities, the two-level algebra and the numerical release bounds.
