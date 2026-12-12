# The energy of a pulse from the entropy of a magnetic interval

**Two observers can weigh the same pulse in two ways.** The seam owners compare the electric work. The face owners compare the quantum entropy slopes for two nested intervals, keeping the source and its clock fixed. On the long-wave c5 line the slopes recover exactly the same work, with coefficient $\pi/c$ per unit radius. This includes the finite width of the pulse. A receiver told on each copy whether and which pulse was launched sees zero conditional entropy gain.

[Replay](pulse.py) · [Readings](readings.json) · [Checks](test_pulse.py) · [Interval clock](../NOTE.md) · [Spatial disk](../../../region/disk/NOTE.md) · [Two-radius test](../PAIR.md)

## Which observers and which work?

Use the regular flat chart of [c2–c5](../../../../../../../../SPEC.md). At the seam joining faces $(0,0)$ and $(1,0)$ in the dual chart, the two face observers average their magnetic fluxes at each paired c3 comparison and divide by $\kappa=18$. Write $B_n=e^\top\Phi_n/\kappa$ with equal weights in $e$. They count $n$ relative to a chosen central comparison. Units here are **$N$ comparisons and $N$ face pitches**, so $t=n/N$, $c=1/\sqrt6$ and an interval of half-duration $L$ has wave radius $R=cL$. These are chart units. The [spatial comparison](../../../region/disk/NOTE.md) also uses a single face $e=\delta_0$ for exact sixfold symmetry. The finite readings differ. Both weights sum to one and have the same scaling limit.

Use $f(t)=(1-t^2)_+^m$, $m=3,4$, and
$$
 F_n=\sqrt N f(n/N),\qquad B_N(f)=\sum_n F_n B_n .
$$
Prepare the c5 blank with probability $1-p$, and each displacement $\exp(\mp i B_N(f))$ with probability $p/2$. Discard the choice before comparing entropy. Work is the change per unit $p$ at zero. Keep the same preparation at every $L>1$. This is a commissioned field packet. It differs from the [material rate derivative](../../../region/QUANTUM.md), where the vacuum occupation has zero first variation. Here the pulse changes occupation at first order in its **probability**.

Write $C$ for oriented face incidence and $H=C^\top C$. The free flux obeys the second-order recurrence with middle coefficient $2I-H/9$. Adding the opposite times therefore writes the generator exactly as $w^\top\Phi_0/\kappa$, where
$$
 w=F_0 e+2\sum_{n=1}^{N-1}F_n T_n(I-H/18)e .
$$
Here $T_n$ is the Chebyshev polynomial. Its support in face adjacency extends at most $N-1$ steps from the two faces. By c4 the midpoint electric shift is $\pm Cw$, the magnetic shift zero, and every charge is unchanged. The c2 conserved form $Q$ in units $Nh/(2\kappa)$, $h=1/3$, gives the excess
$$
 E_N=N\|Cw\|^2/108 .
$$
The owners can compare signed mean shifts on separate calibration copies, counting each seam once. Cross terms with the blank cancel. The normalization also has a check from the face records alone.

**Preparing the whole interval.** A midpoint kick cannot change earlier records. Start before the earliest report with the free solution whose midpoint has the stated data. For electric displacement $Cz$ and magnetic displacement $Ha$, back up one step by $z_{\rm old}=z-Ha/3$, $a_{\rm old}=a+z_{\rm old}/3$. To prepare these earlier data $(z,a)$ use two consecutive circulation writes with streams $-3a$ and $z+3a-Ha/3$, one c2 step between. The [tests](test_pulse.py) propagate forward through the full interval. Enlarge the chart by the needed cone or take the plane first. All measurements concern repeated copies, with quadrature access as in the [ordered magnetic measurement](../NOTE.md). No simultaneous sharp values for incompatible quadratures are assumed.

Real displacements are an instrument assumption. There is an integer version for the derivatives. At square $N$ all the coefficients of both writes are rational. Take a common denominator $M$ and multiply both by $M$. An integer circulation can use repeated [signed unit tours](../../../../../../../row_27/phase_source/README.md) with the charged stock returned along its access path through neutral singles and the compensating stocks parked outside. This uses the preparation convention of no field step during each set of tours. Give the two displaced arms probabilities $p/(2M^2)$ each. The quadratic work and the entropy derivative below are unchanged. This gives no uniform bound on preparation cost or required copies, and no equivalence at fixed nonzero $p$.

## Work from the signed magnetic readings

Let $b_n$ be half the difference in the two signed magnetic means, for unit pulse amplitude. Free evolution gives odd $b_n$ and
$$
 b_n=2\,\operatorname{Im}\langle B_n B_N(f)\rangle_0,\qquad
 d_n=N(F_{n+1}-F_{n-1})/2,\qquad
 \sum_{n=1}^N d_n b_n=E_N .
$$
Indeed, in orthonormal modes of $H$ at eigenvalue $\lambda$, put
$\theta=2\arcsin(\sqrt\lambda/6)$, $\Omega=\sqrt{\lambda(1-\lambda/36)}$.
The c5 weight of a normalized face flux mode on $e^{-in\theta}$ is $V=\lambda/(36\Omega)$ with the zero mode omitted. The centred difference gives $N\sin\theta$ and the half-history sum gives $N\sum_j V_j\sin\theta_j |w_j|^2$. Since $\sin\theta=\Omega/3$, this equals the electric work exactly. Using $\theta$ instead of $\sin\theta$ fails the finite test. Thus the energy calibration uses the field step and the signed response independently of the entropy calculation.

Take the plane limit, then $N\to\infty$ at fixed smooth tests. For small physical lattice momentum $k$ the eigenvalue is $\lambda=(3/2)|k|^2+O(|k|^4)$, $\theta\sim c|k|$, $V\sim\theta/12$. The integration measure is $A\,d^2 k/(2\pi)^2$, $A=\sqrt3/2$, and the squared receiver weight tends to one. With $\omega=N\theta$ the limiting ordered covariance and work are
$$
 W(t-u)=\alpha\int_0^\infty \omega^2 e^{-i\omega(t-u)}d\omega,\quad
 \alpha=\frac{A}{24\pi c^2}=\frac{\sqrt3}{8\pi},\quad
 E=\alpha\int_0^\infty \omega^3 |F(\omega)|^2d\omega,\quad
 F(\omega)=\int f(t)e^{i\omega t}dt .
$$
The kernel is understood on smeared readings. In fact $\left|\sum_n F_n e^{in\theta}\right|\le C_m N^{3/2}(1+N\theta)^{-m-1}$ by repeated finite differences since the $m$th derivative has bounded variation. This controls the tails also for the work. There is only one zero of $\theta$ on the reciprocal torus. The sign of the imaginary part is fixed by the earlier-to-later response.

## Entropy of the interval

The [clock derivation](../NOTE.md#which-clock-makes-the-undriven-line-stationary) maps $(-L,L)$ to $s=2\operatorname{atanh}(t/L)$, with
$\xi=dt/ds=(L^2-t^2)/(2L)$. The weighted field $\xi^{3/2}B(t)$ has stationary spectrum $G(\nu)=\alpha(\nu^2+1/4)/(1+e^{-2\pi\nu})$ in this coordinate. Its positive-frequency commutator and the occupation of the normalized oscillator follow from the two orders of the measurement,
$$
 j=G(\nu)-G(-\nu)=\alpha(\nu^2+1/4)\tanh(\pi\nu),\qquad
 n=G(-\nu)/j=(e^{2\pi\nu}-1)^{-1},\qquad \nu>0 .
$$
Thus the Gaussian blank is thermal on these modes. The clock here labels receiver modes. There is no change of the source schedule. The same pulse now has test $g(s)=f(t)/\sqrt{\xi}$ and squared oscillator displacement per unit frequency $P(\nu)=j(\nu)|\widehat g(\nu)|^2$.

**A finite receiver and its limit.** In each of finitely many disjoint positive-frequency bins $I$, keep the normalized wave packet parallel to the displacement restricted to that bin. Drop any empty bin. The squared displacement is $a_I=\int_I P$ and the blank occupation is $n_I=\int_I P n/a_I$. The modes are independent at the Gaussian blank because both cross covariances vanish. These are fixed quadratures chosen before varying $p$. At finite frequency cutoffs away from zero they can be approximated in the covariance norm by smooth frequency packets, dividing by $\sqrt j$ and adding conjugate negative frequencies for real tests. Their inverse transforms can be cut off smoothly in $s$ since the weight grows only quadratically. This uses reports strictly inside the interval. Normalize the finite commutator matrix after approximation. At each fixed faithful finite-mode blank the quadratic modular coefficients and displacement means are continuous under this approximation and the preceding lattice limit.

The entropy derivative in nats of these modes is
$$
 S'_L(0)=\sum_I a_I\log(1+1/n_I)
 \quad\text{at finite resolution}.
$$
To see why, write $\sigma_p$ for the mixture of the restricted blank and its two displacements. All three arms have the same entropy. The entropy gain equals the weighted sum of their relative entropies to $\sigma_p$. It is bounded above by the weighted sum relative to the blank, since the difference is the relative entropy of the mixture to the blank. For a displaced thermal mode the latter comparison to the blank costs the squared displacement times the thermal coefficient, by taking the expectation of the number operator. For the lower bound retain just the two displaced terms, divide by $p$ and use lower semicontinuity of relative entropy as $\sigma_p$ approaches the blank. This proves equality for the right derivative. Keeping the arm label and averaging the conditional entropies gives zero.

Within each bin $\log(1+1/n_I)$ lies between the endpoint values of $2\pi\nu$. This also holds for the eigenmodes of any enlargement by orthogonal packets in that bin, by the bounds on the compressed occupation operator. Their total displacement power is unchanged. The error relative to weighting by $2\pi\nu$ is at most $2\pi$ times the maximum bin width times the retained power. Refining and removing cutoffs gives
$$
 S'_L(0)=2\pi\int_0^\infty \nu j(\nu)|\widehat g(\nu)|^2d\nu .
$$
This is a limit of **entropy derivatives** on the smoothed line. It involves neither subtraction of divergent continuum entropies nor taking all microscopic modes of a finite chart first.

## Eliminate the unknown moment

The test $-g'(s)$ corresponds to $q=\xi'f/2-\xi f'$ in $t$. By the two frequency orders the last integral equals $2\pi\,\operatorname{Im}\langle B(f)B(q)\rangle_0$. In the original clock
$$
 \widehat q=\frac{i}{2L}\left(L^2\omega F+\omega F''+3F'\right).
$$
Integration by parts in the ordered covariance now gives, for the same pulse at every radius,
$$
 S'_L(0)=\pi(LE-J/L),\qquad
 J=\alpha\int_0^\infty \omega^3|F'|^2d\omega,\qquad
 \boxed{\frac{b S'_{b/c}(0)-a S'_{a/c}(0)}{b^2-a^2}=\frac{\pi E}{c}},\quad c<a<b .
$$
One can check the moment on the very same signed magnetic records. Replace derivatives by the centred difference above. The estimator of $J$ is $\sum_{n=1}^N(t^2 d_n-t F_n)b_n$, $t=n/N$, using oddness of the response. It converges by the same finite-difference bounds applied to $t f,t^2 f$ and their first differences. This is a commutator check of the continuum generator. The finite-chart entropy need not equal its continuum prediction at finite $N$.

## Which stress and which support?

The two-dimensional free wave has a canonical scalar description with $B=\kappa_0\partial_t\chi$, $\kappa_0^2=A/6$. Its derivative covariance has coefficient $\kappa_0^2/(4\pi c^2)=\alpha$. The scalar here encodes a circulation. Only its differences enter the electric reading. For the even time pulse, evolving its generator to the midpoint gives a shift with spatial Fourier transform $\pm\kappa_0 F(c|k|)$ and zero velocity. Equivalently
$$
 \delta\chi(r)=\pm\frac{\kappa_0}{c^2\beta_m}(1-r^2/c^2)_+^{m-1/2},
 \qquad \beta_m=\pi\binom{2m}{m}/4^m .
$$
Indeed integration along one transverse coordinate gives $\pm\kappa_0 f(x/c)/c$, which fixes the Fourier transform by rotation. The midpoint pulse is compact inside $r\le c$. The finite lattice support bound above is larger.

There is a direct link to the electric meter. Set $h_m=\delta\chi/\kappa_0$ for the positive sign. In the three unit bond directions $d$, the scaled differences $N^{3/2}(w_{j+d}-w_j)$ on cells of area $A/N^2$ converge in squared norm to $A\,d\cdot\nabla h_m$. Indeed the Fourier symbol of the difference contributes $N(e^{ik\cdot d/N}-1)\to ik\cdot d$ against $F(c|k|)$ in scaled momentum. This gives weak convergence against smooth tests. Convergence of the summed squared norms follows from $E_N\to E$ and $\sum_d dd^\top=(3/2)I$, since $A(3/2)/108=c^2\kappa_0^2/2$. The uniform bound on scaled support then gives convergence of the measured spatial second moment too.

For $u=\delta\chi$ the excess canonical energy density is $T_{00}=c^2|\nabla u|^2/2$ at that instant. Energy current vanishes and the stress $c^2(\partial_i u\,\partial_j u-\delta_{ij}|\nabla u|^2/2)$ has vanishing spatial trace and angular average in two dimensions. Parseval gives $\int T_{00}=E$. For the moment, differentiating the vector $k F(c|k|)$ gives
$$
 \int (r/c)^2 T_{00}\,d^2x
 =\alpha\int_0^\infty \omega\left[(F+\omega F')^2+F^2\right]d\omega=J
$$
by parts, using real even $f$. Direct radial integration then yields
$$
 E=\frac{\pi\kappa_0^2(2m-1)}{2c^2\beta_m^2(2m-2)},\qquad J=E/m .
$$
This picks out the canonical moment for this pulse. A scalar improvement $-\zeta c^2\nabla^2 u^2$ leaves $E$ unchanged and shifts the moment by $-4\zeta\int u^2d^2x$. Either fixed moment drops out of the paired slope. Equivalence of the full scalar algebra to the magnetic line is no premise here. The [disk comparison](../../../region/disk/NOTE.md) treats the spatially accessible algebra separately. Disjoint intervals of the magnetic time line generally fail to commute, as seen from $W(t-u)=2i\alpha/(t-u-i0)^3$.

### Move the pulse relative to the interval centre

For $f(t-\tau)$, $1+|\tau|<L$, multiplication by $e^{i\omega\tau}$ leaves $E$ fixed and sends the line moment to $J+\tau^2 E$ since $F$ is real. The entropy slope therefore falls by exactly $\pi E\tau^2/L$. The [tests](test_pulse.py) hold the interval at $L=4$ and translate the source by $\pm 1/4$. For comparison with the [disk timing check](../../../region/disk/NOTE.md), a one-record offset is $\tau=1/N$. In raw pitches $R_{\rm raw}=NcL$ and raw work $E_{\rm raw}=E/N$, the continuum expression gives
$$
 \frac{6 R_{\rm raw}\,[S'_L(0)-S'_{L,\text{shifted}}(0)]}{\pi E_{\rm raw}/c}=1 .
$$
This substitution checks units. Convergence of slopes for fixed offsets in scaled time does not by itself give uniform control of a one-record second difference.

The timing test distinguishes the line moment from the instantaneous canonical spatial moment. At offset $\tau$ evolve $u$ freely from its turnaround. Let $I(\tau)=\int u^2d^2x$ and $J_{\rm sp}(\tau)=\int (r/c)^2(\dot u^2+c^2|\nabla u|^2)d^2x/2$. The wave equation and integration by parts in two dimensions give
$$
 J_{\rm sp}''=2\int\dot u^2d^2x,\qquad
 I''=4\int\dot u^2d^2x-4E .
$$
Both first derivatives vanish at zero. Hence $J_{\rm sp}''(0)=0$ whereas the line moment has curvature $2E$. Their exact relation is
$$
 J+\tau^2 E=J_{\rm sp}(\tau)-I(\tau)/2+I(0)/2 .
$$
The improvement $\zeta=1/8$ would give the same curvature and a different constant. A timing test alone cannot distinguish that improvement from the line law.

## Numerical checks and scope

The [replay](pulse.py) first forms the circulation by the Chebyshev recurrence and steps the c2 flux forward. It measures the electric moment at seam midpoints relative to the centre of the pair. Then it computes the thermal occupations and displacement powers on the continuum line by independent quadrature.

| $m$ | $E_{100}$, both meters | Electric moment | Line moment | Limiting $J$ | Paired slope, quadrature | $\pi E/c$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1.763593 | 0.587095 | 0.587865 | 0.588084 | 13.576339 | 13.576450 |
| 4 | 2.149768 | 0.536831 | 0.537489 | 0.537677 | 16.550338 | 16.550339 |

The two work meters agree within $10^{-12}$ at $N=16,36,64,100$. For $L=3,4,5$, [readings](readings.json) include bins of widths $1/4,1/32$ and the refined integral through $\nu=128$. The table pairs 3 with 5. The [tests](test_pulse.py) change the frequency cutoff to 256 and vary both grids. Each of the three interval integrals then differs from its analytic slope by less than $10^{-5}$ for both shapes. They also differentiate the entropy of a non-Gaussian mixture in a truncated thermal oscillator. These are simulated means and numerical checks. The exact result uses the analytic limits, with no uniform finite-shot claim.

A pulse at its turnaround evolves freely afterwards. Its work and first law on this line do not establish a stationary material source, a three-dimensional proper ball or fixed-volume area stationarity. In particular the earlier material source cannot inherit this entropy response just by matching its mean work. The implication to an inward acceleration and its common strength still requires those links or another proved observer route.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond.line
python3 -B -W error -m "$p.pulse" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/source/diamond/line
~~~
