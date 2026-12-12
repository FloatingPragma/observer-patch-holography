# Can a steady opening turn the two-star signal into an inverse-square pull?

**There is an attractive static term on the natural positive-energy interpolation. Its price falls as the fifth power of inverse distance.** The corresponding one-pitch difference falls as the sixth. On the registered clock a finite average of actual exchange responses recovers the leading coefficient within 0.63%. A separate one-record test distinguishes the two dynamics even at a nonzero exposure of $10^{-6}$. These results concern a static expansion and a response comparison. Neither gives an acceleration at fixed coupling.

[Calculation](estimate.py) · [Readings](readings.json) · [Independent checks](test_estimate.py) · [Lean scalar bounds](Comparison.lean) · [Two releases with the field running](../NOTE.md) · [Earlier oscillator comparison](../../../../lattice/NOTE.md)

## Keep the clocks and the stars fixed

Use the [two canonical stars](../NOTE.md#which-carrier-survives-the-change-of-clock), each with six vacancy exits of signed write $-1$ and three internal exchanges of write $4$. Both are at their static minimum before exchange, on the c5 transverse blank. The field and the material hand remain distinct. A and B pair their continuing c3 counts. At matched counts, receivers of a c2 pulse measure a mode by its electric recurrence $E_{n+1}+E_{n-1}=2\cos\theta\,E_n$ with $2(1-\cos\theta)=\lambda/9$. A low-frequency flight comparison therefore gives $c=1/\sqrt6$ face pitches per paired count on this chart. Use $R$ pitches along a Bravais axis. An isolated equal-charge exchange with the unit gap measures the booked material exposure $g$ per count. It commutes with field evolution and has zero electric write. These calibrations supply neither a proper-time lapse nor a selection of $g$.

Let $F$ be the unreduced sum of the c4 longitudinal price and the positive one-mode angles $\theta$ times their occupation numbers, dropping the constant blank price. Write $M$ for the all-contact material generator in the [previous experiment](../NOTE.md). Compare
$$
 U_g=e^{-iF}e^{-igM},\qquad H_g=F+gM .
$$
The first is the sequence with the material booking placed just before each field step. The second spreads the same exposure uniformly through the count. It is a candidate interpolation. The optical calibration and the isolated equal-charge hand agree on both. Below the order of limits is explicit, since the free one-step phase alone does not specify the interaction between appointments.

## An observable distinction at finite coupling

At one star record the probability of one specified departure word, retaining all field records. Write $p_q$ for that probability with $q=1,4$ now the magnitude of the write. From the [one-hop spectrum](../NOTE.md#can-one-continue-a-resting-band-with-a-weak-opening-at-every-record) take $X=\delta_q+\sum\theta_j$, with $\delta_1=1/162,\delta_4=2/81$ and a Poisson measure of intensity $q^2\nu$. Put
$$
 C_q(s)=\mathbb E e^{-isX},\qquad
 A_q(s)=\mathbb E e^{-sX},\qquad
 D_q=\mathbb E\left[\left(\frac{\sin(X/2)}{X/2}\right)^2\right]
$$
with the same density on all three orientations. The amplitude to first order in $g$ is a single kick on the booked hand. In the continuous model it integrates $e^{itX}$ over $0\le t\le1$. Thus $4p_q/g^2$ has leading value 1 in the first case and $D_q$ in the second.

Here is a finite error bound. On the four-stock sector $0\le M\le108$ since at most twelve edges act, each with mismatch cost at most eight and exchange cost at most one. Subtract the initial diagonal $105/2$. The resulting operator has norm at most $55.5$ and norm $3/2$ on the opening by the nine distinct departures. The same bounds hold for the interaction-picture operator and the initial eigenvector of $F$. Two Duhamel integrations, keeping the remaining propagation unitary, bound the omitted amplitude by $42g^2$. Thus each leading value above has error at most $4(42g+(42g)^2)$ for $g>0$.

For all real $x$,
$$
 (1-\cos x)/6\le 1-\operatorname{sinc}^2(x/2)\le x^2/12 .
$$
The right estimate follows by averaging $1-\cos((t-u)x)$ over the unit square. For the left it suffices that $\sin^2 y\le y^2/(1+y^2/3)$. This holds trivially above $y^2=3/2$ and below it by the cosine series through order six. With $\Omega=3\sin\theta$ the one-edge weight is $1/(108\Omega)$ on the uniform Fourier torus. Thus
$\int(1-\cos\theta)d\nu\ge1/972$
using $\Omega\le3$ and the mean $\lambda=6$. Also $\int\theta d\nu<3/800$ by monotonicity of $\theta/\sin\theta$ up to $\pi/3$. It follows that
$$
 1-D_4\ge (1-e^{-16/972})/6\ge16/(988\cdot6),
 \qquad 1-D_1\le[(1/162+3/800)^2+1.05(3/800)]/12.
$$
At $g=10^{-6}$ the same reading $4(p_1-p_4)/g^2$ has magnitude **below 0.00034** for the booked sequence and is **above 0.0019** for the continuous one. Numerical leading values are $D_1=0.999758$, $D_4=0.995759$. This is a distinction of predicted means. No detector precision for probabilities of order $10^{-13}$ is assumed.

In fact no substitution $F+gV+o(g)$ with a bounded norm-differentiable perturbation can implement the booked sequence exactly on this plane. In a one-swap output the first derivative requires division by $\int_0^1e^{itX}dt$. The [positive six-quantum density](../NOTE.md#can-one-continue-a-resting-band-with-a-weak-opening-at-every-record) at $X=2\pi$ makes that vector nonnormalizable. This argument concerns the chosen unwrapped $F$ and regular perturbations. Changing the many-quantum branches or admitting singular dependence on $g$ is a separate problem.

## Calculate the static term without assuming two isolated oscillator lines

First consider the continuous alternative. On the canonical word with blank radiation take minus the logarithm of its imaginary-time return amplitude divided by duration. Subtract the two separate comparisons. Take the coefficient with two powers of each local material rate **at zero rate first**, then let duration grow. This defines the connected static coefficient $U_{22}$. It does not commute a finite coupling through an infinite-time limit. Only two off-diagonal moves at each end can contribute. One must leave and the other return on the same bond. The diagonal terms alone cannot couple separated openings. Thus the result also gives the first separation-dependent coefficient with a common rate $g$, multiplied by $g^4$. Nothing is truncated in the photon sectors.

Let $u,v$ index the nine oriented contacts at A and B. Write $q_u,q_v$ with signs, $L$ for the longitudinal projection and $P$ for the complementary transverse projection in mode space. The two intervals of excursion have lengths $s,t>0$ and relative start $x\in\mathbb R$. Define
$$
 d_{uv}(x)=\int\frac{P_{uv}(dk)}{36\Omega(k)}e^{-\theta(k)|x|},\qquad
 K_{uv}(x)=\frac{L_{uv}}{54}\delta(x)-d_{uv}''(x),\qquad
 B_{uv}=\int_0^s\!da\int_0^t\!db\ K_{uv}(x+b-a).
$$
The first term measures the price of simultaneous longitudinal changes. The second gives the four endpoint contractions $d(x)-d(x+t)-d(x-s)+d(x+t-s)$ of the vacuum electric displacements. In a single oscillator these follow by commuting the annihilators through the creators at earlier times, with each propagation factor $e^{-\theta|x|}$. Multiplying all modes and the longitudinal factor gives exactly
$$
 U_{22}=-\frac1{16}\sum_{uv}\int_0^\infty\!ds\int_0^\infty\!dt\,
 A_{|q_u|}(s)A_{|q_v|}(t)
 \int_{\mathbb R}\!(e^{-q_uq_vB_{uv}}-1+q_uq_vB_{uv})\,dx .
$$
Each hop contributes $1/2$. Integrating the relative start counts every ordering once, and the common start supplies the duration. The logarithm removes independent returns. The added linear term sums to zero. The three inner and six outer writes separately sum to compact gradients at each station. The transverse contraction thus vanishes and the remote longitudinal contraction also vanishes. Equivalently $\int B\,dx=stL_{uv}/54$. The integrand after subtraction is nonnegative.

### Why the apparent instantaneous interaction cancels

In $K$ the entire contact distribution has coefficient
$$
 \frac{L_{uv}}{54}+\int\frac{\theta}{18\Omega}P_{uv}(dk).
$$
Since $\theta/\Omega=1/3+O(\lambda)$, the leading sum is the identity divided by 54, zero at distinct edges. The remainder is exponentially local. Its multiplier is analytic in $\lambda$ through the band, and its zero at $\lambda=0$ removes the transverse projector denominator. Omitting either the longitudinal price or the contact from differentiating the vacuum kernel would leave a spurious inverse-square contribution in $K$.

For bond midpoints separated by $rN$, the regular part has expansion
$$
 K_{uv}(x)=\frac{J}{r^3}a_u^T T(cx/r)a_v+O((r+|x|)^{-5}),\quad
 T(z)=\frac{3NN^T}{(1+z^2)^{5/2}}-\frac{I}{(1+z^2)^{3/2}},
 \quad J=\frac{c^2\sqrt3/2}{72\pi(3/2)^{3/2}} .
$$
Here $a$ is the unit dual direction. Indeed the regular multiplier is $-P\theta^2e^{-\theta|x|}/(36\Omega)$. In midpoint coordinates use $\lambda\sim(3/2)|k|^2$. The leading Fourier transform follows by two directional derivatives of $1/(2\pi\sqrt{r^2+c^2x^2})$, the transform of $e^{-c|k||x|}/|k|$. The next symbol on a dyadic annulus of radius $h$ has size $O(h^3 e^{-b h|x|})$ with derivatives of order $j$ costing $h^{-j}$ for some $b>0$. The dispersion correction costs $O(h^3|x|)$ relatively before absorbing a factor $h|x|$ in the exponential. Integration by parts gives the extra factor $(1+hr)^{-6}$ after including the measure $h^2$. Summing proves the stated remainder. Away from zero all derivatives decay exponentially in $|x|$ and spatial integration by parts suffices.

In particular $|B|\le C\min(s,t)/R^2$ at large range, and $\int |B|^2dx\le C s^2t^2/R^5$ by the regular kernel norm, with exponentially small contact corrections. For the contact alone the overlap of the intervals has squared integral at most $st\min(s,t)$. The exponential decay $A_q(s)\le e^{-\delta_qs}$ absorbs the length growth and justifies the return limit. The cubic remainder contributes $O(R^{-8})$ using the regular supremum $Cst/R^3$. In the quadratic term, shifts of $x$ have no first-order effect on its integral. The first-order spatial offsets cancel on interchanging identical stations and their bond indices. Second derivatives of the displayed kernel cost two further inverse powers with integrable length moments. Thus with
$$
 \chi_q=\int_0^\infty s^2 A_q(s)ds=2\mathbb E X^{-3},
 \quad \alpha=3\chi_1+24\chi_4,
 \quad \boxed{U_{22}=-\frac{171\pi}{128}\frac{(J\alpha)^2}{32c R^5}
        +O(R^{-7})}
$$
the one-pitch price difference is positive with leading power six. Indeed $\sum q_u^2\chi_{|q_u|} a_u a_u^T=\alpha I$ by the star geometry. The integral of $\operatorname{tr}T^2$ is the integral of $9/(1+z^2)^5-6/(1+z^2)^4+2/(1+z^2)^3$, giving $171\pi/128$. The numerical coefficient of $-R^{-5}$ is $31,096,188$ in paired-count units per fourth power of the material exposure. This is an asymptotic coefficient. The longer intrinsic interval is 162 counts and a point approximation at short range is unjustified.

## What can actually be read on the discrete hand?

The stations can estimate the low-frequency response by two comparisons. No imaginary-time propagator is needed as an instrument.

1. On a separate copy at each lag $n$, apply the contact rotation $e^{igS/2}$ at zero and read the mean full swap $S$ by odd and even parity at $n$. The half difference at $g=\pm\pi/2$ is $-\operatorname{Im}\langle S(n)S(0)\rangle=-\operatorname{Im}C_q(n)$. The sign follows from $S^2=I$. Keep both outcomes. Define a finite sum of these signed readings with the opposite sign,
$$
 \widehat\chi_q=\sum_{n=1}^{259200} n^2 e^{-n/7200}\operatorname{Im}C_q(n).
$$
2. Use the unit electric pilot at each pair of bonds to measure the causal phase. Obtain the real covariance from the c5 blank or the signed pilot spectrum with the c5 weights. The constant used below is the **product** of these two isolated calibrations with the two-station response. The finite filter is an analysis setting chosen for its error bounds. The law does not specify that the bodies implement it.

**Filter error.** Set $\eta=1/7200$. At one spectral value $X$, extending the sum to infinity gives the imaginary part of
$\sum_{m\in\mathbb Z}2/(\eta+iX+2\pi i m)^3$
by Poisson summation of the one-sided damped quadratic. For $m=0$ the ratio to $2/X^3$ is $(1-3u)/(1+u)^3$ with $u=(\eta/X)^2$. The relative loss is at most $6(\eta/\delta_q)^2$. For $X\le6$ the other terms have total magnitude below 91 by isolating the nearest alias and summing the inverse cubes. For $X>6$ their sum has magnitude at most $2/\eta^3+1$ by the geometric sum and $X>6$. To reach this set, the sum of photon angles exceeds 5.975. After any $j<6$ selected distinct quanta, at least $5.975-1.05j$ remains. Summing the products of angles over ordered distinct six-tuples and using the Poisson factorial moment gives the bound
$$
 p_q\le (3q^2/800)^6/\prod_{j=0}^5(5.975-1.05j)
$$
on that spectral tail. The discarded time sum costs less than one by integrating $n^2e^{-\eta n}$ beyond $36/\eta$. Use the [unit displacement mass bound](../../../../../cold/source/history/after/NOTE.md#does-the-gain-settle-at-large-range) $d_0<0.012$. The zero-quantum part alone gives $\chi_q\ge2(1-0.012q^2)/\delta_q^3$. Hence
$$
 \frac{|\widehat\chi_q-\chi_q|}{\chi_q}\le
 6(\eta/\delta_q)^2+
 \frac{92+(2/\eta^3+1)p_q}{2(1-0.012q^2)/\delta_q^3}
 <0.0031.
$$
This implies a relative error below 0.0063 in the squared response. The [Lean checks](Comparison.lean) cover the scalar inequalities. The time and operator arguments are analytic. This bound concerns the filter bias for exact expectations. A systematic parity error $b$ per lag could add up to $2b/\eta^3$ to a susceptibility, so high precision matters.

| Write magnitude | Continuous response | Finite record filter |
|---:|---:|---:|
| 1 | 8,460,410 | 8,434,745 |
| 4 | 122,637 | 122,614 |

### Why the two-station return comparison gives the same power

Let $O_u(s)=(S_u(s)S_u(0)-S_u(0)S_u(s))/(2i)$ for a single addressed contact. Use interaction-picture times of the free field on the two initial stars. Place the B comparison at lag $n$ with its own interval $t$. Define $H_{uv}(n)$ as the [positive-frequency kernel with longitudinal phase](../../../../../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). For $n>s$ set
$$
 Z=q_u q_v[H(n)-H(n+t)-H(n-s)+H(n+t-s)].
$$
The longitudinal linear part cancels. In either order each local two-swap operator restores the original stock word. Reversing that order reverses the transverse displacement and conjugates the local vacuum amplitude. Multiplying the four signed products therefore gives
$$
 \langle O_u(s)O_v(n,t)\rangle
 =\operatorname{Im}C_{|q_u|}(s)\operatorname{Im}C_{|q_v|}(t)\cosh Z+
 \operatorname{Re}C_{|q_u|}(s)\operatorname{Re}C_{|q_v|}(t)\sinh Z .
$$
The [tests](test_estimate.py) check the ordering on two material alternatives per side and a shared oscillator. The comparison is reconstructed from the measured kernels, with no direct joint measurement of noncommuting operators presumed. The real part of $C_q$ follows from the two-swap interference in the probability of departure. The calculation with every cross kernel set to zero has $Z=0$ and zero imaginary comparison at every lag. In particular keeping only the overlap of each individual loop would predict no response.

Sum the imaginary part with weight $1/8$ over all bond pairs and $s,t=1,\ldots,259200$ with damping $e^{-\eta(s+t)}$. Sum over $n$ with a smooth gate in $cn/R$ supported in $(0.96,1.04)$ and equal to one near 1. Take $R\to\infty$ at this fixed memory so $n>s$. The linear term vanishes by the separate compact gradients. The quadratic term has the same leading magnitude as $-U_{22}$ with $\chi$ replaced by $\widehat\chi$.

To see this use the [smooth front proof](../../../../../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient). Each temporal difference product supplies $st\theta^2$ at low frequency, so the zero alias of degree $j$ is $O(R^{1-3j})$. Through degree 14 a nonzero alias requires some $\theta\ge0.44$, up to rapidly decreasing errors. There the [group speed bound](../NOTE.md#the-first-front) gives $|\nabla\theta|<0.96c$. Integration by parts in that momentum is uniform on the chosen gate. Degrees at least 15 give $O(R^{-6.5})$ by the uniform $O(R^{-1/2})$ kernel bound. In the continuum the two differences replace the leading kernel by
$-stJ a_u^TT(-i(z+i0))a_v/R^3$ with $z=cn/R$, by differentiating twice. In the square the imaginary part is supported at the positive pole $z=1$. Its integral is half the full Euclidean integral, by rotating the upper-half-plane contour to the positive imaginary axis. Equivalently apply the pole identities to the rational trace. This gives the factor $171\pi/256$ and the stated normalization. As in the continuous calculation, the first correction from bond offsets is odd under swapping the two inventories. In the time differences the first correction to $st\theta^2$ is $i(t-s)st\theta^3/2$, also odd under that interchange. Both cancel in the complete sum. The other symbol and dispersion errors start two powers down in the zero alias by scaling momentum as $1/R$ under the smooth transformed gate. Thus the total error is $o(R^{-6})$, sufficient for the leading one-pitch difference when the same scaled gate is used. All time and distance limits here keep the memory fixed. There is no bound uniform in its removal.

### Finite check on the propagation factor

For the propagation alone take $s=t=1$, replace the response factors by the separately filtered $\widehat\chi_q$ and keep the quadratic comparison. Use the full positive lag sum in the Abel limit. Here the two angles in the product sum to at most $2\pi/3$. This checks the long-distance transfer used in the previous derivation. It does **not** simulate 259,200-count excursions at short distances.

For a pair of harmonic angles the imaginary lag sum gives $\tfrac12\cot((\theta_1+\theta_2)/2)$. Use the [two contour identity](../../../../lattice/NOTE.md#why-the-second-contour-enters). The second difference supplies $4\sin^2(\theta/2)=\lambda/9$. Multiplication by $2\sin\theta/(s+\lambda/9)$ converts the unit displacement weight to $P\lambda/[54(9s+\lambda)]$. Thus for face boundary $C$ and $B(s)=C(C^TC+9s)^{-1}C^T/54$ the finite proxy is
$$
 \frac1{32\pi}\sum_{uv} q_u^2q_v^2\widehat\chi_{|q_u|}\widehat\chi_{|q_v|}
 \int_0^\infty [B_{uv}(4\sinh^2(\xi/2))^2-B_{uv}(-4\cosh^2(\xi/2))^2]d\xi .
$$
The replay evaluates the plane Green function by summing one Fourier direction analytically and integrating the other, with all 81 contact offsets. Doubling the filter grid and increasing the Green quadrature from 12 to 18 points per panel changes the final ratios by less than 0.0001%. The numbers are quadrature estimates. The amplitude used in the check is $30,926,131$.

| Pitches | Ratio to predicted fifth power | Ratio to one-pitch difference |
|---:|---:|---:|
| 8 | 1.19478 | 1.24849 |
| 16 | 1.04635 | 1.06150 |
| 32 | 1.01145 | 1.01558 |
| 64 | 1.00286 | 1.00394 |
| 128 | 1.00071 | 1.00099 |

The free field, both types of current, their local memory and the optical rate give a consistent stationary comparison at this order. The filtered record is an independently specified instrument. The response of two moving packets under repeated bookings at fixed nonzero coupling, their inertial calibration on that sequence and the transfer to proper times and ranges remain open. The result excludes an inverse-square interpretation of this leading stationary term on the stated chart.

### Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair.field.secular
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/dispersion/recoil/pair/field/secular
python3 -B -W error -m "$m.estimate" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Comparison.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
