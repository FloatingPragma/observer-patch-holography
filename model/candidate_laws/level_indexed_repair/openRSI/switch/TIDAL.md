# Switching clocks with both gravitational polarizations

**[PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · 2a and 2b · 1 January 2027.** What can two arrays of observers agree on when each array uses a different reading to start its detectors? Here each observer measures relative acceleration of nearby free test bodies. The arrays combine those tidal readings with measurements of their rates. We give a clock change that preserves probabilities for every matched linear measurement of the **entire free radiative field** on a flat three-torus. There is no translation or reflection symmetry restriction on the waves or the new clock surface.

There is a cost to identifying modes by the same inertial frequency rule in both descriptions. For the explicit detector below, **every smooth nonconstant spacelike change of the starting surface** from an inertial slice gives a creation block of infinite squared norm. A finite pair of frequency bands already gives a quantitative lower bound. A single unitary on that fixed Fock representation cannot perform the change. There is a consistent algebraic change of description.

This extends the [circumference example](GRAPHS.md) to arbitrary three-dimensional tilts. It addresses the polarization and gauge issue raised in [Chen, PCR-11636, §2.4](https://github.com/TianyuCodings/physics-commons-solutions/blob/6143590f3f7816efda165ad572c45d7f146867cf/PC-001069/submission/SOLUTION.md) for a particular **spatially nonlocal** choice of observable. It makes no claim about transverse traceless coordinates intrinsic to the tilted surface. The clocks, inertial frame, metric, quantum commutators and ideal detectors are supplied. The scope is linearized vacuum gravity with homogeneous modes removed. The [nonlinear integrability issue](GRAPHS.md#which-graviton-is-measured) remains.

## What the observers measure

Use the same signature and periods as in the [two-clock example](GRAPHS.md#two-clock-readings-with-turns), now with $X=(x,y,z)$. Use an inertial orthonormal tetrad for all observers in the background. A separation vector $\xi$ of nearby test bodies has first-order relative acceleration $-E_{ij}\xi^j$ in this frame, where $E_{ij}=R^{(1)}_{0i0j}$. The arrays measure linear combinations of these components and their rates. Linearized curvature is unchanged by infinitesimal coordinate transformations because the background curvature vanishes. Changes of tetrad or sampling position of perturbative size also multiply zero background curvature at this order.

On the surface $t=f(X)$, with $\eta=\sup|\nabla f|<1$, write

$$
 E_f=E(f(X),X),\qquad P^E_f=(\partial_t+\nabla f\cdot\nabla_X)E\big|_{t=f(X)}.
$$

Use the densitized future normal derivative of each **fixed tetrad component**. One can specify it by varying the sampling surface in its normal direction while retaining the tetrad. The required quantum apparatus measures real linear smearings of the pair, including mixed quadratures. Distinct incompatible choices use separate copies. Two marginal histograms alone would not supply their joint characteristic function for arbitrary linear combinations. No simultaneous list of sharp values of conjugate fields is presumed.

## Recover the two sets of mode amplitudes

First work with smooth real classical solutions. At every nonzero spatial wavevector $k$ put $K=|k|$ and choose real symmetric tensors $e_1(k),e_2(k)$ orthonormal for double contraction, trace free and perpendicular to $k$. Use $e_s(-k)=e_s(k)$, possible by choosing once per pair on the discrete lattice. Use unnormalized plane waves $w_k=\exp(ik\cdot X-iKt)$ and normalized spatial averages.

To see that this captures the two radiative degrees of freedom, impose harmonic gauge on the free solutions. Trace reversal gives four wave constraints and wave equations. For each nonzero null Fourier component, the four residual wave gauge parameters can first cancel $h_{00}$ and then $h_{0i}$, since the time frequency is nonzero. The harmonic condition for index zero now sets the trace to zero and the three other conditions give transversality. Conversely each such tensor wave solves the vacuum equations, including the linear Hamiltonian and momentum constraints by normal projection on any graph. Write the resulting spatial perturbation as

$$
 h^{TT}_{ij}=\sum_{k\ne0,s} e_{s,ij}(k) b_{s,k} w_k + \text{complex conjugate}.
$$

The positive-frequency coefficients for $k$ and $-k$ are independent. In this inertial gauge $E_{ij}=-\partial_t^2 h^{TT}_{ij}/2$. Thus every component is a wave, and its positive-frequency coefficient is $K^2\sum_s e_{s,ij}(k)b_{s,k}/2$. This relation is used for inversion on solutions. The measured curvature itself is gauge invariant.

The following formula uses only the current surface, its specification and the measurements on it:

$$
 b_{s,k}=\frac{i}{K^3} e_s^{ij}(k)
 \left\langle \overline{w_k(f,X)}
 \big[P^E_{f,ij}-i(K-k\cdot\nabla f) E_{f,ij}\big]\right\rangle .
$$

For each component the integrand is the symplectic flux pairing with the conjugate plane wave. Its integral is unchanged between Cauchy surfaces since both fields solve the wave equation and the torus has no boundary. On the flat slice it gives $-2iK$ times the positive-frequency curvature coefficient, which proves the formula. It includes the polarization tensors **at the recovered wavevectors** and the inverse curvature factor $2/K^2$. In particular there is no projection of the pulled-back metric into a presumed transverse traceless gauge on the graph.

## Which coordinates are changed

Choose $c_0>0$ once to normalize the kinetic term of each orthonormal polarization. Set
$$
 \varphi_s=c_0\sum_{k\ne0} b_{s,k}w_k+\text{complex conjugate}.
$$
The reduced quadratic Einstein action in inertial transverse traceless gauge has one common positive prefactor times the integral of $|\partial_t h^{TT}|^2-|\nabla h^{TT}|^2$. Orthogonality of the tensors at the paired wavevectors gives the sum of the two scalar actions with kinetic coefficient $1/2$ after this normalization. The map is real and invertible on the radiative solutions by the mode expansion. The symplectic form is therefore the direct sum of the normalized scalar wave forms.

Our array uses the two recovered fields to compute **graph data** for each polarization,
$$
 Q_{s,f}=[\varphi_s(f(X),X)],\qquad
 P_{s,f}=(\partial_t+\nabla f\cdot\nabla_X)\varphi_s\big|_{t=f(X)}.
$$
As [before](GRAPHS.md#which-graviton-is-measured), integrated momentum is zero and the brackets quotient by spatial constants. The wave Cauchy problem and conservation of flux make the data map $S_f$ a symplectic isomorphism. The prescription is nonlocal in the tidal measurements and depends on the reference frame. For a smooth graph and smooth smearings the Fourier filtering is well-defined. In particular $k\cdot X-K f(X)$ has gradient of size at least $(1-\eta)K$, so pairing a plane wave on the graph with a fixed smooth test function decays faster than any power by repeated integration by parts. Factors from one normal derivative grow at most linearly in $K$. This permits the smeared formulas also at the level of the free field algebra.

Use $T_{gf}=S_g S_f^{-1}$ to transport the symplectic test vector of an observable. It satisfies the identity, inverse and composition laws. The induced Weyl algebra isomorphism and inverse pullback of probability assignments preserve the characteristic function of that observable and of every real linear combination in a commuting family, hence every matched joint probability. This is [the overlap argument](GRAPHS.md#what-the-clocks-can-agree-on) on both polarizations. The two sinusoidal displays with monotone branch records work here as well for $0<f<\pi$. Branch labels and the spatial frame are independent inputs. This is a reduced quantization with prescribed clock readings. It does not represent the full nonlinear constraint algebra.

## A finite witness against one fixed frequency rule

At each surface use the same Fourier frequency $|k|$ on its labels to form annihilation coordinates from $Q_{s,f},P_{s,f}$. In these coordinates the transformation is now proved to be the direct sum of two scalar changes. Let $A=\langle|\nabla f|^2\rangle$, $D=(1+\eta)^4+\langle(\Delta f)^2\rangle$, and let $N_\Lambda$ count the nonzero input lattice vectors of length at most $\Lambda$ in **three dimensions**. The [finite-band proof](GRAPHS.md#a-bound-for-two-finite-measurement-bands) gives, for $\Lambda\ge1,R>0$,

$$
 \sum_{s,s'}\sum_{0<|\ell|\le\Lambda}\sum_{0<|k|\le R\Lambda}
 |\beta_{sk,s'\ell}|^2\ \ge\
 \frac{2 N_\Lambda}{16D^{3/4}}
 \left(\frac{2A}{3}-\frac{D}{R^2}\right)_+^2 .
$$

The two changes from the circle calculation are the two independent polarizations and the average transverse gradient fraction $2/3$. For $A>0$ choose one sufficiently large $R$ and let $\Lambda$ increase. The Hilbert–Schmidt test fails. For a constant shift the creation block vanishes. These are finitely many **filtered modes** in each witness, which can require extended tidal smearings.

The failure depends on what the observers decide to compare. As a control, retain the recovered $b_{s,k}$ themselves at both arrays. Their map is the identity. Or transport the original positive-frequency convention along with the measurement. Neither procedure gives an invariant production of real particles from a change of clock.

## Three-dimensional check

Use $f=\pi/4+(\cos x+\cos y+\cos z)/8$. Here $A=3/128$ and $D$ can be enlarged to $631/256$. With $\Lambda=1,R=32$ one coefficient per polarization at $\ell=(0,1,0), k=(1,-1,0)$ already exceeds the per-polarization lower bound. Its squared magnitude is

$$
\frac{(\sqrt2-1)^2}{4\sqrt2}\,J_1(1/8)^2 J_0(1/8)^4.
$$

This follows by expansion of the three exponential factors in the Fourier integral. The alternating series lower bounds $J_1(1/8)>1/16-(1/16)^3/2$ and $J_0(1/8)>1-1/256$ suffice. The [checker](tidal.py) proves the comparison by rational inequalities.

For a polarization control take $\ell=(1,0,0)$ with cross polarization in the $yz$ plane and inspect the raw graph Fourier vector $k=(0,1,1)$. The projection onto the plus tensor built with transverse axes $x$ and $(y-z)/\sqrt2$ has tensor overlap of magnitude $1/2$. The wave restriction mixes these spatial frequencies since the Fourier coefficient at their difference has magnitude $J_1(1/8)^3>0$. Direct projection after restriction can therefore introduce a spurious second polarization. The conserved inversion followed by resynthesis keeps a pure cross input in the cross field.

Run **python3 -IBS tidal.py**. In a separate numerical test it reconstructs both amplitudes at five wavevectors from a real superposition on a $16^3$ quadrature grid. Ignoring the normal correction changes an amplitude by more than $0.01$ on the tilted graph. Both prescriptions agree within $10^{-10}$ on the constant-shift control. The quadrature checks signs and normalization. The exact inference uses the flux identity.
