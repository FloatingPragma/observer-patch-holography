# What the sky average fixes on an outgoing cone

**2b · Conditional result.** The full angular mean of the clock and pencil comparison is fixed by two normal constraints, even in the presence of regular linearized vacuum perturbations. Six axial readings suffice for the specified [metric family](../COMPLETION.md). At finite radius arbitrary vacuum perturbations can change those six readings. A control below distinguishes the two statements.

Use lengths and durations in units of the fixed de Sitter radius. Fix the emission event, the emitter's proper retarded time $u$, and directions in its nonrotating orthonormal frame. Follow outgoing null generators before caustics. Take $r^2$ to be proper transverse pencil area at reception per solid angle **at emission**, monotone on the region used. The receivers compare successive emissions on their own proper clocks. The identification of the [v5 statistical measurements](PLAN.md) with these records is a physical premise. All variations are first order at the round background, on $0<r<1$.

## The two constraints

Write bars for normalized full-sky averages. In the cone coordinates $g_{rr}=g_{rA}=0$ and $\det g_{AB}=r^4\det\gamma_{AB}$ for unit sphere metric $\gamma$. Average the perturbation over rotations fixing the emitter. The averaged angular vector vanishes. The angular tensor has zero trace by the determinant condition, so its rotational average vanishes too. Linearization of $G+3g$ commutes with this average by background symmetry. The only remaining metric components are therefore those of the spherical ansatz to first order. No spherical symmetry of the individual solution is required.

For the spherical metric take
$$
 ds^2=-e^{2\psi}Fdu^2-2e^\psi du\,dr+r^2d\Omega^2,\qquad
 F=1-r^2-2m/r.
$$
For its two-dimensional block $g_2$, the radial warped-product contraction gives
$$
 G_{ab}=-2\nabla_a\nabla_b r/r+
 (g_2)_{ab}\left(2\Box_2 r/r+(F-1)/r^2\right).
$$
Indeed the two-sphere adds $-2\nabla^2r/r$ to the base Ricci tensor and $2(1-F)/r^2-4\Box_2r/r$ to scalar curvature. Here $\Box_2 r=F_r+F\psi_r$, $\Gamma^r_{rr}=\psi_r$ and $2\Gamma^r_{ur}=e^\psi(F_r+2F\psi_r)$. Hence the exact $rr,ur$ entries of $G+3g$ are $2\psi_r/r,2e^\psi m_r/r^2$. With $J=\delta(G+3g)$, $\Psi=\delta\psi$ and $\mu=\delta m$, regularity and the central clock fix both integration constants to zero. Thus
$$
 \Psi'=r\bar J_{rr}/2,\qquad \mu'=r^2\bar J_{ur}/2,\qquad
 H(r)=\frac{1-r^2}{2r^2}\int_0^r t\bar J_{rr}(t)dt
      -\frac1{2r^3}\int_0^r t^2\bar J_{ur}(t)dt .
$$
The last equality uses $N=d\tau/du$ at fixed areal radius and direction, and $H=\delta\overline{(N^2+r^2-1)}/(2r^2)=(1-r^2)\Psi/r^2-\mu/r^3$. The regular centre excludes a point mass. The fixed clock excludes retiming the cone. The cosmological coefficient is held fixed.

At the vertex the limiting tangents are $\partial_r=n+e$, $\partial_u=n$ for unit spatial direction $e$. Write $J_{ii}$ summed over the three spatial axes. Then
$$
 H(0)=\frac{J_{nn}+J_{ii}/3}{4}-\frac{J_{nn}}6
 =\frac{J_{nn}+\operatorname{tr}_g J/2}{6}
 =\frac{\delta(\mathrm{Ric}-3g)_{nn}}6 .
$$
This equals one sixth of the Ricci variation evaluated in a **varying unit frame**. In arbitrary coordinates the subtraction of $3\delta g$ matters. [Cone.einstein](Cone.lean) uses this trace reversal at one common event.

## The specified source

On $u=0$ the background embedding is $X=O+r(n+e)$ with $\partial_u X=n+rO$. Put $E=p(n)$, $D=E+b\cdot e$, $P=E^2+|b|^2/3$. The [source formula](../REGION.md) has $s=1$, $s_r=0$, $s_u=r$, $B=rD$, $B_r=D$, $B_u=E$. It gives
$$
 T_{rr}=D^2,\quad T_{ur}=ED+|b|^2-E^2-5r^2D^2,\qquad
 \bar T_{rr}=P,\quad \bar T_{ur}=|b|^2-5r^2P.
$$
For $J=4\alpha T/7$ the integrals give
$$
 H=\frac{\alpha}{7}\left[(1+r^2)E^2-(1-r^2)|b|^2/3\right].
$$
This uses the stress profile **on the cone**. Through-origin spacelike samples alone do not specify that profile without a continuation. The conformal representative gives the [directional result](optics.py) $\alpha[2ED-(1-r^2)D^2]/7$, quadratic in $e$ so that the six-point mean agrees.

## A moving receiver and errors

For a receiver at $R=r+\epsilon\xi(u,e)$ the first variation of $N^2$ acquires $-2r\xi+2\partial_u\xi$. The measured $R^2$ cancels the first term only. An angular velocity of first order about a fixed direction enters at second order. Correct the observed $H$ by **subtracting** $\partial_u\delta\overline{R^2}/(2r^3)$ from consecutive area measurements, or establish zero mean drift independently. These formulas presume matched rays and clocks in the background. A coordinate-static endpoint need not be areally static.

If errors on the two averaged source entries up to $r$ are bounded by $e_{rr},e_{ur}$, the implied error in $H$ is at most $(1-r^2)e_{rr}/4+e_{ur}/6$. Add $(e_{N^2}+e_A)/(2r^2)+e_{\dot A}/(2r^3)$ for errors on the measured variations of squared rate, area and area drift. A finite angular average also needs its own quadrature bound.

## Explicit vacuum control for the six axes

In conformal flat coordinates on unit de Sitter, emit at $\eta=-1,x=0$. Use
$$
 g=\eta^{-2}[-d\eta^2+(\delta_{ij}+\epsilon h_{ij})dx^idx^j],
 \quad h_{ij}=P_{ij}(\eta^3(d\cdot x)^2+\eta^5/5),
$$
where $d=(1,1,0)/\sqrt2$, $v=(1,-1,0)/\sqrt2$, $w=(0,0,1)$ and $P=vv^t-ww^t$. The perturbation is transverse and trace free. Substitution in $\mathrm{Ric}-3g$ gives zero time entries and spatial variation $(h''-2h'/\eta-\Delta_x h)/2=0$. This is a smooth local homogeneous solution.

Parametrize the outgoing ray by affine $t$, so $\eta=-1/(1+t)$, $x=te/(1+t)$ and tangent $l=\eta^2(1,e)$. The parallel timelike vector $n$ equals $\partial_\eta$ modulo $l$ along the background ray. In a transported orthonormal frame the perturbed tidal term is
$$
 W(t)=\delta [g(\mathrm{Weyl}(n,l)l,n)]
 =-\frac{\eta^2}{2}(h''-h'/\eta)(e,e)
 =\frac{3[1+t^2(d\cdot e)^2]P(e,e)}{2(1+t)^5}.
$$
Here $\delta$ varies the entire contraction. For the middle equality, the time-space connection matrix is $-I/\eta+\epsilon h'/2$. In $R^0{}_{i0j}$ the constant-curvature contribution $\eta^{-2}(I+\epsilon h)$ cancels, leaving $(h''-h'/\eta)/2$.

The area radius equals affine distance to first order since the transverse tidal perturbation has zero trace. For a geodesic emitter the connecting field between emissions starts at $n$ with zero derivative. In a parallel frame its background value is $n-t^2l/2$, and its second derivative is $-l-\mathrm{Weyl}(n,l)l$ to first order by the Jacobi equation and $g(n,l)=-1$. Thus the directional addition to $H$ is $r^{-2}\int_0^r(r-t)W(t)dt$. The sky means of $P(e,e)$ and $(d\cdot e)^2P(e,e)$ both vanish. Their six-axis means are $0$ and $1/6$, giving
$$
 H_6-H=\frac{1}{4r^2}\int_0^r\frac{(r-t)t^2}{(1+t)^5}dt
      =\frac{r^2}{48(1+r)^3}.
$$
At $r=4/5$ this is $0.00228624$ per unit perturbation, despite zero $J$. A twelve-direction control uses the normalized cyclic permutations of $(0,\pm1,\pm\varphi)$, $\varphi=(1+\sqrt5)/2$. Their fourth moments are $1/5$ on each axis and $1/15$ for mixed squared pairs, so this particular contaminant averages to zero. Higher angular modes still need control. The full-sky constraint and its vertex limit survive this example.

**A finite six-axis bound.** For any smooth additional vacuum perturbation under the same geodesic-emitter conditions, let $M$ bound $|\partial_t^2 W|$ on the six segments. At zero the six-axis average of $W$ vanishes by trace freeness of the electric Weyl tensor. The derivative inserts $\nabla_{n+e}$ in the transported contraction. Its spatial part is odd under $e\mapsto-e$ and its time part still has zero trace. Taylor's theorem therefore bounds the contaminating mean by $Mt^2/2$ along the cone and by **$Mr^2/24$ in the measured $H_6$**. In particular the six-axis intercept survives smooth vacuum freedom. No such $M$ is measured in the [clock simulation](reader.py).

For the [four-shell check](comparison.py) put $x_i=r_i^2$. The residual at an interior $x_i$ from linear interpolation of the extreme readings acquires at most $Mx_i/12$ from this freedom. The two-extreme estimate of the intercept acquires at most $Mx_1x_4/[12(x_4-x_1)]$. These follow by applying the bound to each term with absolute interpolation weights. Sampling, finite intervention steps and clock calibration need separate errors.
