# Repeated cooling of the same confined signal

**The mean energy falls exponentially in accumulated weak exposure.** If the initial excess is $H$, after exposure $t$ the two partners predict an excess $He^{-t}$ and a mean of $(H/\Omega)(1-e^{-t})$ recorded flips. This holds for every input with finite mean confined energy, even if it has a definite phase. No number cutoff enters the prediction. The timing, spin resets and pulse selection are commissioned. The required number of paired records diverges in this limit.

[Pair energy](../../../README.md) · [One operation](../energy.py) · [Port calibration](../ports.py) · [Integer checks](bounds.py) · [Finite schedules](readings.json) · [Two-round controls](test_limit.py)

## What is compared

Keep the same confined oscillator throughout. Its excitation number is $N=c^\dagger c$, with energy above the blank $\Omega N$ in the conserved quadratic. We compare ensemble means of this local energy, reconstructed on separate stopped copies, and the total number of terminal $Z=-1$ readings. A number-resolving instrument is unnecessary. For example the three readings of the squared electric quadrature at successive stops recover its general quadratic moment: under the free turn the quadrature has cosine and sine components. Its square has frequencies $0,\pm2\theta$, distinct here, and the constant term is proportional to the oscillator energy including its fixed zero point. Subtract the common blank. Keep free field steps out of the booked operations.

Use the two commissioned contacts with $\lambda=7,6$, $\cos\theta=1-\lambda/18$, $\Omega=3\sin\theta$, and $\alpha=\sqrt{\lambda/(18\Omega)}$. One round takes $n+k$ paired free comparisons with $k>n$. Take a new spin in the $Z=+1$ eigenstate, apply the [ordered displacements](../energy.py), read the spin, and return or replace the local instrument without resetting the oscillator. The next round begins immediately. In the interaction frame common to the **whole history**, round $j$ starting at zero has
$$
 a=\alpha(1-e^{in\theta}),\quad b=-a e^{ik\theta},\quad
 a_j=a\,e^{ij(n+k)\theta},\quad b_j=b\,e^{ij(n+k)\theta}.
$$
The order is $D(a_j X)$ followed by $D(b_j Y)$, with Pauli matrices $X,Y,Z$ in the convention $Y|0\rangle=i|1\rangle$ and $D(d)=\exp(d c^\dagger-\bar d c)$. The spin is read only after both. Use a fresh fair sign for each common circulation triggered by a flip. The common write and free transport preserve the orthogonal complement of the confined mode. The next spin instrument must couple only to that mode.

Write
$$
 \rho=|a|,\quad q=4\rho^2,\quad
 \delta=|b/a-i|,\quad g=|1-e^{2i(n+k)\theta}|.
$$
Take $n\theta\to0$, $k\theta\to-\pi/2$ modulo $2\pi$. Such integers with $k>n$ exist by density. If $\theta/(2\pi)$ were rational then $2\cos\theta$ would be a rational algebraic integer, whereas $(18-\lambda)/9$ is nonintegral. Thus $\rho,\delta\to0$ and $g\to2$. Choose the round count $m$ so $mq\to t$.

## Finite estimates

All expectations below retain both outcomes. Put $E_j=\langle N\rangle_j$, $\tau_j=\langle c^2\rangle_j$, $M_j=\sqrt{\langle(N+1)^2\rangle_j}$ at the start of round $j$. First assume $M_0<\infty$. Let $p_j$ be the unconditional flip probability at this round, allowing arbitrary correlations with prior outcomes. For $\rho\le1/6$, $mq\le T$, $g>0$, define
$$
 M=e^{11T/4}(M_0+3/2),\qquad
 B=T[5\rho M^2+(5\delta/2+q)M]
   +\frac{qM}{g}(3+5T/2)+TE_0 q/2 .
$$
Then, for this finite schedule,
$$
 \begin{aligned}
 |E_m-E_0 e^{-mq}|&\le B,\\
 \left|\sum_{j<m}p_j-E_0(1-e^{-mq})\right|
   &\le T(3\delta M+15\rho M^2+B)+TE_0q/2 .
 \end{aligned}
$$
These estimates control unbounded observables directly. They need no independence between flips.

### One round and moment propagation

Suppress $j$ on the two displacements and set $A=a_j c^\dagger-\bar a_j c$, $B_1=b_j c^\dagger-\bar b_j c$. Use a normalized purification $\psi$ with the fresh spin appended. The Heisenberg transform of $c$ by $U=e^{B_1Y}e^{AX}$ is $c+d$ where
$$
 d=a_j X+b_j e^{-AX}Y e^{AX},\quad
 d_0=\langle0|d|0\rangle=-i b_j\sinh(2A),\quad
 \langle0|d^\dagger d|0\rangle=2\rho^2-2\operatorname{Im}(\bar a_j b_j)\cosh(2A).
$$
In particular $\|d\|\le2\rho$, $d^2=a_j^2+b_j^2$, and $\|[c^\dagger,d]\|\le2\rho^2$ by commuting through the two displacements. The spectral theorem for the skew generator gives $\|d_0\psi\|\le2\rho\|A\psi\|\le4\rho^2\sqrt{E_j+1}$, also for $d_0^\dagger$. It follows directly that
$$
 E_{j+1}+1\le(1+12\rho^2)(E_j+1),\qquad
 |\tau_{j+1}-\tau_j|\le10\rho^2(E_j+1).
$$
For the second inequality expand $(c+d)^2$ and use Cauchy–Schwarz on the two cross terms.

For the second moment put $\Lambda=c^\dagger d+d^\dagger c+d^\dagger d$, with spin compression $\Lambda_0$. The commutator bound gives
$$
 \|\Lambda\psi\|\le4\rho\sqrt{E_j+1}+6\rho^2\le5\rho\sqrt{E_j+1},\qquad
 \|\Lambda_0\psi\|\le\rho^2(11M_j+4).
$$
Indeed $\|A c^\dagger\psi\|\le(1+\sqrt2)\rho M_j$ and $\|A c\psi\|\le2\rho M_j$ by the ladder coefficients. Move $c^\dagger$ through $d_0$, then use these two bounds and the commutator. Expanding $\|(N+1+\Lambda)\psi\|^2$, only the cross term uses the spin compression. Since $E_j+1\le M_j$,
$$
 M_{j+1}^2\le (1+22\rho^2)M_j^2+33\rho^2M_j,
 \qquad M_{j+1}+3/2\le(1+11\rho^2)(M_j+3/2).
$$
Consequently $M_j\le M$. The calculations hold first on the finite number core, then on the domain of $N$ by the displayed bounds and continuity.

### Two different effects of the same spin

The ladder coefficients give $\|A^2\psi\|,\|B_1 A\psi\|,\|B_1^2\psi\|\le5\rho^2 M_j$. From $|\sin x-x|\le x^2/2$,
$$
 \|(d_0-2a_j A)\psi\|
 \le 10\rho^3 M_j+4\delta\rho^2\sqrt{E_j+1}.
$$
The mean of $d^\dagger d$ is at most $2\rho^2\delta+16\rho^4(E_j+1)$ by $1-\cos x\le x^2/2$. Therefore
$$
 E_{j+1}=(1-q)E_j+4\operatorname{Re}(a_j^2\bar\tau_j)+r_j,\qquad
 |r_j|\le q[5\rho M^2+(5\delta/2+q)M].
$$
The extra term is coherent squeezing. Dropping it in a single collision would fail, for example, on a real coherent amplitude aligned with $a_j$. In that case it cancels the leading energy loss.

By contrast the flipped amplitude has first-order part $A+i B_1$, within $2\rho\delta\sqrt{E_j+1}$ of $-2\bar a_j c$. The vector remainder after first order in $U$ is bounded by
$\|A^2\psi\|/2+\|B_1 A\psi\|+\|B_1^2\psi\|/2$ by expanding each exponential with its unitary remainder. The actual flip amplitude has norm at most $4\rho\sqrt{E_j+1}$ by bounding $U-I$ one factor at a time. Comparing squared norms gives
$$
 |p_j-q E_j|\le q(3\delta M+15\rho M^2).
$$

### Why the ordered kicks cool

Iterate the energy recurrence. The squeezing sum has phases $e^{2ij(n+k)\theta}$ multiplied by $(1-q)^{m-1-j}\bar\tau_j$. Multiplication by $1-e^{2i(n+k)\theta}$ leaves two endpoints bounded by $2M$, the variation of the monotone weights bounded by $M$, and the changes of $\tau_j$ bounded in sum by $10m\rho^2 M$. This gives the middle term in the bound for $B$. It is precisely the continued free rotation that removes squeezing from the limit. Rephasing every collision to the same axis invalidates this argument.

The accumulated remainder is bounded by $T$ times the one-step coefficient. Since $|e^{-q}-(1-q)|\le q^2/2$, the difference of the two $m$th powers costs at most $Tq/2$. This proves the energy estimate uniformly through $m$. Sum the probability estimate, use the uniform bound for $E_j-E_0 e^{-jq}$ and integrate the exponential over each step. The left rectangle error is at most $q^2/2$ per step. This proves the count estimate.

### Finite mean energy suffices

For arbitrary finite $E_0$ the first-moment inequality gives $E_j+1\le e^{3T}(E_0+1)$. Also $p_j\le16\rho^2(E_j+1)$, so $\sum p_j\le4T e^{3T}(E_0+1)$. Both final mean number and accumulated mean count are positive linear functionals of the initial density operator. Their positive forms are thus uniformly bounded by a constant times $N+1$. In a purification, projection onto the first $L$ levels converges in the $(N+1)^{1/2}$ norm. Cauchy–Schwarz for each positive form bounds the error by that tail norm times a uniformly bounded sum of norms. Take the schedule limit at fixed $L$, then remove the projection. The limiting number and count means are $E_0e^{-t}$ and $E_0(1-e^{-t})$ as claimed. This establishes these moments without asserting trace convergence of the whole output process.

## Finite certificates for the two pairs

The [replay](bounds.py) takes the initial energies from [the local receipts](../../../readings.json). The opening and addresses come from release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The displacement on the c5 blank, phase mixture and subsequent comparisons are proposed experiments. A coherent displacement of mean occupation $\mu=H/\Omega$ or its uniform phase mixture has $M_0^2=1+3\mu+\mu^2$. At both pairs $M_0<1.1$, so $M<55$ through exposure one using $e^{11/4}<e^3<21$.

The waits were obtained by taking a continued-fraction convergent $p/n$ of $\theta/(2\pi)$ and choosing $n<k<2n$ with $kp$ congruent to the nearest integer to $3n/4$ modulo $n$. The certificates check the actual phases, independently of this method of selection. Round each component of $(18-\lambda+i\sqrt{\lambda(36-\lambda)})/18$ down in units $1/S$ for $S=10^{100}$. Repeated squaring and multiplication round down at the same precision. For exponent $j\le10^{18}$ the Euclidean error is bounded by $(5j-3)/S$. Indeed one leaf costs at most $2/S$, a product costs its two prior errors plus their product and $2/S$, and the product of the errors is below $1/S$. The rational enclosures use
$$
 q=\frac{8\lambda(1-\cos(n\theta))}{18\Omega},
 \qquad \delta^2=2(1+\sin(k\theta)),\qquad
 g^2=2(1-\cos(2(n+k)\theta)).
$$
Both schedules satisfy $\rho<10^{-15}$, $\delta<10^{-14}$, $g>1$, $mq\le1<(m+1)q$. The extra error in each ideal mean from the last fraction of a step is at most $q$ here. The rational bounds on **one** preparation give number error below $2\cdot10^{-11}$ and count error below $7\cdot10^{-11}$ relative to the exposure-one prediction. Multiply the former by $\Omega$ for energy. For occupied-minus-blank differences add the two error bounds. Printed ideal values are rounded.

| Faces | Paired free records | Remaining energy | Mean flips | Mean common work |
|---|---:|---:|---:|---:|
| 38077–38078 | $5.91\,10^{47}$ | 0.00656928 | 0.00475352 | 0.00132042 |
| 77348–77458 | $3.06\,10^{45}$ | 0.00766416 | 0.00588944 | 0.00196315 |

These are estimates for finite schedules from inequalities, with no enumeration of those histories. The [direct tests](test_limit.py) independently expand the two-spin histories into coherent displacement paths. They compare rotating and frozen axes, check the opposite quadrature sign on the blank and reject a single-count error in either long schedule. The [finite quiet-blank obstruction](../../quiet/NOTE.md) is respected. The flip background and blank energy approach zero at fixed exposure in the limit. Exact silence of any nontrivial finite word is not inferred.

## Where the work goes

The return pulse uses the orthogonal common channel only after a flip. Given the preceding history including that outcome, draw a fresh fair sign independently. A displacement of either sign adds the same quadratic cost $W=(12-\lambda)/18$, plus a term linear in the sign and in the existing field. The latter cancels conditionally, even if old pulses overlap or return. The free step conserves the quadratic between pulses. Thus the mean added common work is exactly $W\sum p_j$. This argument concerns total work. It supplies no particular outgoing profile or detector reading for a train of pulses.

Since $W<\Omega$, the common work is only $W/\Omega$ of the lost confined energy in the limit. The remaining decrease is 0.00996745 and 0.01120603 in the table's two settings. The energy of the controllers, timing and fresh records has no closed budget here. The exposure parameter $t$ is not elapsed observer time. The flip rate per paired free comparison tends to zero for the displayed limit. This calculation gives no sustained gravitational source, acceleration or optical delay.

Run from RER with Python and NumPy. The certificate itself uses only the standard library.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling.limit
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.bounds" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
~~~
