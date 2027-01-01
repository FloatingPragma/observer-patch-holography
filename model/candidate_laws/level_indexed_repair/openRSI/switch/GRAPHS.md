# Can two arrays of clocks use the same vacuum for the circumference readings?

**[PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · 2a and 2b · 1 January 2027.** Consider one polarization of *linearized* vacuum gravity on a flat spatial three-torus. At a specified reading of each clock, observers record how the length of a circle varies from place to place and how fast it changes along the normal. They may compare the same measurement using two different sets of clocks. On every smooth nonconstant spacelike graph in the class below a **single fixed inertial Fock representation** fails to implement the change of data by a unitary. We give a finite lower bound using only finitely many input and output modes. The same clock-conditioned probabilities can still be transported exactly by changing the representation with the clocks.

The metric, test clocks, canonical commutators and quantum representation are supplied in this comparison. The benchmark asks for the full nonlinear field with internal clocks. Neither that construction nor its impossibility follows here. No vacuum, spectrum or gravitational unit is inferred for the microscopic repair law.

The [tidal measurement](TIDAL.md) extends the comparison to both polarizations for arbitrary graph tilts in three spatial dimensions, using a nonlocal detector.

## Two clock readings, with turns

Use signature $(-,+,+,+)$, coordinates $X=(x,y)$ and $z$, each spatial direction of period $2\pi$, and units with $c=\hbar=1$. Array A reports on the flat surface $t=0$. Array B reports on $t=f(X)$ with $f$ smooth and $\eta=\max|\nabla f|<1$. The arrays have the same spatial labels. These labels and dates are part of the specified apparatus.

For an example with actual reversals of both displayed hands, set $0<f(X)<\pi$ and give the observers test readings $\sin t$ and $\sin(t-f(X))$. They retain which monotone half-cycle each reading belongs to, including the cycle number. Use the two increasing zeros of cycle zero for the surfaces above. Wherever one hand turns, the other still runs. The gradients are timelike away from their respective turns. Each branch gives graph slices, and these open clock domains together cover the test spacetime. For $f=\pi/4+\cos x/2$ both selected surfaces lie entirely in a single pair of overlapping monotone domains. An overall constant shift is immaterial to the bound.

The half-cycle record matters. At A's display zero, the two orientations at $0$ and $\pi$ give opposite signs for a mode with mean proportional to $\cos x\cos t$. They would be confused by a reader given only the displayed value. This example uses prescribed test clocks, with no backreaction or claim that they solve gravity's matter constraints.

## Which graviton is measured?

Work in the subspace independent of $z$ and even under $z\mapsto-z$. Let $a,b=t,x,y$, with $m_{ab}$ the background metric on those three coordinates. For any real solution $\phi$ of the massless wave equation on $\mathbb R\times\mathbb T^2$ put

$$
 h_{ab}=-2\phi m_{ab},\qquad h_{az}=0,\qquad h_{zz}=2\phi.
$$

The trace is $-4\phi$, so the trace reverse has only $\bar h_{zz}=4\phi$. It obeys harmonic gauge since $\partial_z\phi=0$, and the linearized Einstein tensor $-\Box\bar h_{\mu\nu}/2$ vanishes. In particular both the linearized Hamiltonian and momentum constraints hold on *every* graph by normal projection. The scalar wave here comes from the metric. Compare the [polarized circle reduction of Choquet-Bruhat and Moncrief](https://arxiv.org/abs/gr-qc/0112049).

On any graph the fractional change in circumference of the $z$ loop through $X$ is $\langle h_{zz}\rangle_z/2=\phi(f(X),X)$ to first order. A periodic infinitesimal coordinate change adds $\partial_z\xi_z$ to the integrand, with zero loop average even for a $z$-dependent generator. A first-order displacement of the chosen loop or clock surface has no first-order effect on the background circumference, which is constant. The change of that circumference along neighboring normal displacements gives $n^\mu\partial_\mu\phi$, where $n=(1,\nabla f,0)/\sqrt{1-|\nabla f|^2}$ is the background unit future normal. This is also the linearized $zz$ component of extrinsic curvature in the displayed gauge with sign $K=\mathcal L_n\gamma/2$. We use the derivative of the loop reading as the definition. The coordinate rates of the two hands need not agree.

To check physical polarization, take a nonzero spatial wavevector $\ell$ in the $X$ plane, $L=|\ell|$, $u=\ell/L$ and $v$ a unit transverse vector in that plane. For a mode proportional to $\exp(i\ell\cdot X-iLt)$ add $\partial_\mu\xi_\nu+\partial_\nu\xi_\mu$ with covariant components $\xi_t=\xi_u=\phi/(iL)$, $\xi_v=\xi_z=0$. This cancels $h_{tt},h_{uu}$ and leaves $h_{tu}=0$. The only remaining entries are $h_{zz}=-h_{vv}=2\phi$, a transverse traceless polarization for *this* wavevector. The other polarization has a $vz$ entry and is odd under reflection. Each nonzero mode now identifies its own polarization without imposing a flat transverse gauge on the graph. Flat linearized gravity has just these two radiative polarizations per vector. Equivalently, after imposing harmonic gauge, the four residual null-wave gauge parameters remove the four time components, and the harmonic condition then enforces transverse traceless spatial data. Translation in $z$ and reflection preserve the chosen graphs.

The flat transverse traceless quadratic action is proportional with positive coefficient to $\int[(\partial_t h^{TT}_{ij})^2-|\nabla h^{TT}_{ij}|^2]$. In its spatial integral opposite Fourier vectors pair, and the squared tensor coefficient is $2^2+(-2)^2=8$ independently of direction. Absorb this constant, the $z$ period and the gravitational prefactor into one positive normalization $\varphi=c_0\phi$ so the reduced kinetic term is $\frac12\int(\partial_t\varphi)^2$. The scalar symplectic current of two solutions is conserved. Thus on any graph its flux gives the same canonical symplectic form as on the flat slice, with data

$$
 Q_f=[\varphi(f(X),X)],\qquad
 P_f=(\partial_t+\nabla f\cdot\nabla_X)\varphi\big|_{t=f(X)}.
$$

Here the spatial derivative acts **before** restriction. The density multiplying the normal derivative is the background graph area factor $\sqrt{1-|\nabla f|^2}$. This identification uses the conserved reduced symplectic form and the measured loop data. It does not equate a single component of the graph ADM momentum with $P_f$.

**Zero modes.** Fix total momentum $\int P=0$ and use only circumference differences, writing $[Q]$ for the quotient by spatial constants. Conservation of the flux of $\partial^\mu\varphi$ preserves the integrated momentum. A constant shift of the entire solution shifts all $Q_f$ by that same constant. Each graph is Cauchy, so these quotients are symplectically isomorphic by solving the wave equation. Choosing a zero-average representative at each graph amounts exactly to deleting Fourier mode zero. This deliberately discards a global size degree of freedom. It does not assume that restriction to a tilted graph preserves zero mean of $Q$ without subtraction.

**Linearization stability.** On a closed flat torus a first-order solution need not be tangent to any family of exact solutions. Quadratic integrability constraints can couple these waves to the homogeneous geometry. See [Brill and Deser](https://doi.org/10.1007/BF01645610). We quantize the free linearized equations after their linear constraints, without imposing the nonlinear integrability conditions. Restriction of a proposed unitary to this block is relevant only if its domain includes these data and it implements this specific comparison.

## A bound for two finite measurement bands

Use the same inertial complex structure on the label torus for both reduced data sets. For nonzero $k\in\mathbb Z^2$ let $K=|k|$ and use annihilation coordinates $(\sqrt K\, Q_k+iP_k/\sqrt K)/\sqrt2$ with orthonormal Fourier coefficients. Write $\beta_{k\ell}$ for the coefficient of the initial creation coordinate of mode $\ell$ in the final annihilation coordinate of mode $k$. In the initial vacuum $|\beta_{k\ell}|^2$ is the contribution from that input to the final mean occupation of $k$. A finite submatrix tests response to specified input modes and lower bounds the corresponding total noise. The output mode is defined by this particular frequency convention at B.

Let $\langle\cdot\rangle$ denote normalized spatial averaging on $\mathbb T^2$, and put

$$
 A=\langle|\nabla f|^2\rangle,\qquad
 D=(1+\eta)^4+\langle(\Delta f)^2\rangle,\qquad
 N_\Lambda=\#\{\ell\in\mathbb Z^2:0<|\ell|\le\Lambda\}.
$$

For every $\Lambda\ge1$ and $R>0$, with $a_+=\max(a,0)$, we obtain

$$
 \boxed{\displaystyle
 \sum_{0<L\le\Lambda}\sum_{0<K\le R\Lambda} |\beta_{k\ell}|^2
 \ \ge\
 \frac{N_\Lambda}{16D^{3/4}}\left(\frac A2-\frac{D}{R^2}\right)_+^2 .}
$$

A nonconstant $f$ has $A>0$, so one fixed sufficiently large band ratio already gives growth at least proportional to $\Lambda^2$. For $f$ constant the change is a flat time translation and all these coefficients vanish.

**Proof.** Restrict $\exp(-i\ell\cdot X+iLt)$ with its normal momentum to the graph and form the final annihilation coordinate. The negative-frequency term gives

$$
 \beta_{k\ell}
 =\left\langle
 \frac{K-L+\ell\cdot\nabla f}{2\sqrt{KL}}\,
 e^{iLf-i(k+\ell)\cdot X}
 \right\rangle
 =\frac{KL+k\cdot\ell}{2L\sqrt{KL}}\,
 \left\langle e^{iLf-i(k+\ell)\cdot X}\right\rangle .
$$

The second equality integrates by parts on the torus. This is the scalar identity of [Torre and Varadarajan](https://arxiv.org/abs/hep-th/9811222) in the form used by [Chen, PCR-11636, §2.1](https://github.com/TianyuCodings/physics-commons-solutions/blob/6143590f3f7816efda165ad572c45d7f146867cf/PC-001069/submission/SOLUTION.md). Chen's §2.2 also gives the scalar high-frequency limit, while §2.4 explains the obstruction to applying it directly to two graviton polarizations. The circle measurement above isolates one invariant polarization. The following estimate works at finite cutoffs without taking that limit.

For fixed $\ell$, give $q\in\mathbb Z^2$ the weights $w(q)=|\langle e^{iLf-iq\cdot X}\rangle|^2$. They sum to one by Parseval. Set $p=q/L$, $s=|p-u|$, and $p_\perp=p-u(u\cdot p)$. With $q=k+\ell$,

$$
 |\beta_{k\ell}|^2=w(q)G^2,\qquad
 G=\frac{s-1+u\cdot p}{2\sqrt s},\qquad
 |p_\perp|^2=2G\sqrt s\,(s+1-u\cdot p)\le 4G s^{3/2}.
$$

Indeed $|1-u\cdot p|\le s$. Set $G=0$ at $s=0$, which is the omitted mode and contributes zero to the transverse moment too.

Two Parseval identities under $w$ are

$$
 \mathbb E|p_\perp|^2=\langle|(\nabla f)_\perp|^2\rangle=:m_u,\qquad
 \mathbb E s^4=\langle|\nabla f-u|^4+L^{-2}(\Delta f)^2\rangle\le D.
$$

The first uses the transverse derivative of $e^{iLf}$. For the second apply $-\Delta/L^2$ to $e^{iLf-i\ell\cdot X}$. Its multiplier after differentiation is $|\nabla f-u|^2-i\Delta f/L$. The modes with $K>R\Lambda$ have $s=K/L>R$ and contribute at most $D/R^2$ to the first moment identity since $|p_\perp|\le s$. On the retained set Cauchy–Schwarz and $\mathbb E s^3\le D^{3/4}$ give

$$
 (m_u-D/R^2)_+\le4D^{3/8}
 \left(\sum_{0<K\le R\Lambda}|\beta_{k\ell}|^2\right)^{1/2}.
$$

The input disk is invariant under reflections and an exchange of the two axes. Thus $uu^\top$ averages to $I/2$, so $m_u$ averages to $A/2$. Convexity of $(m-D/R^2)_+^2$ proves the bound. For a massless scalar on an $n$-torus the identical proof replaces $A/2$ by $(1-1/n)A$. The gravity identification here uses only $n=2$.

**Independent finite check.** For $f=\pi/4+\cos x/2$ one has $A=1/8$, $D=83/16$. Take $\Lambda=2$, $R=16$, so $N_\Lambda=12$ and $K\le32$. Even a single coefficient beats the displayed lower bound, as checked with rational inequalities in [graphs.py](graphs.py). That script also integrates the normal derivative directly for every retained entry for this tilt and for a constant-shift control. The integration is a numerical check. The inequalities and the proof above use no discretized derivative.

## What the clocks can agree on

The [Shale criterion as used for functional evolution](https://arxiv.org/abs/hep-th/9811222) requires a Hilbert–Schmidt creation block for unitary implementation of a linear symplectic change in one bosonic Fock representation. The bound excludes it. This conclusion also applies to an attempted unitary on a larger free linearized Fock space with the inertial polarization splitting if its creation block contains this submatrix. No assertion about the modes outside it is required.

There remains an exact overlap construction for the same measurements. Let $S_i$ send a solution class to its reduced data on a valid branch slice $i$. On any common domain use $T_{ji}=S_j S_i^{-1}$. Conservation of the symplectic flux and uniqueness of Cauchy evolution give $T_{kj}T_{ji}=T_{ki}$. For a Weyl generator $W_i(v)$ labelled by a real phase-space vector via symplectic pairing, send it to $W_j(T_{ji}v)$. This preserves the Weyl relations. If the state on $j$ is the pullback of that on $i$ by the inverse isomorphism, the characteristic functions of each matched smeared measurement agree at every argument. Hence so do its probability laws and the joint laws for commuting families. Equivalently transport the complex structure to $T_{ji}J_iT_{ji}^{-1}$. This is the algebraic route of [Chen §4.2](https://github.com/TianyuCodings/physics-commons-solutions/blob/6143590f3f7816efda165ad572c45d7f146867cf/PC-001069/submission/SOLUTION.md) on the measured gravitational sector.

Transporting A's question to B generally changes the smearing of both the length and its rate. Using unchanged Fourier labels as the same detector on both slices can instead compare different questions. This distinction survives a smooth overlap where neither clock turns. It suggests a precise check for any microscopic clock dictionary. Identify the same physical reading at both observers, retain the branch information, and transport the detector as well as the reported date. Implementing the two geometric readings and their commutator on the reference law remains open.
