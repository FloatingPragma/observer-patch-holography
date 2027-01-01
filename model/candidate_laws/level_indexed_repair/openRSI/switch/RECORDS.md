# One symmetry of the recorded angles fixes their probabilities

**[PC-003481](https://openrsi.foundation/openrsi-physics/commons/p/PC-003481/) · 2a and 2b.** At a marked expansion of a closed universe, observers compare the relative phases of two waves in its metric. Other observers read disjoint pairs of harmonics containing copies of that angle. We construct a preparation for which a single additional symmetry assumption fixes the probability of **every arc of each pointer**. For example the first quarter of the scale receives probability $1/4+3/(10\pi)$, about $0.345493$. That prediction is unchanged on the two [turning clocks](GOWDY.md). We also give a finite bound and show that its square-root dependence on the symmetry error is optimal.

A [second construction](#a-stronger-comparison-that-fixes-the-entire-joint-record) fixes all joint angle bins under one explicitly specified joint relabeling. The classical probability postulates are confined to the angle records that can actually be compared. The argument requires neither an assignment on all physical projectors nor continuity of the assigned probabilities. The symmetry is an extra requirement. The Wheeler–DeWitt equation alone does not impose it.

## The physical product and the instrument

We use the [polarized vacuum Gowdy construction](GOWDY.md#the-readings-and-the-nonlinear-constraint) on the three-torus, in the [Corichi, Cortez and Mena Marugán quantization](https://arxiv.org/abs/gr-qc/0603006). This is a symmetry-reduced field theory with infinitely many inhomogeneous gravitational degrees of freedom. The wave equation for the metric variable $P$ depends on orbit area $pt$, and the homogeneous longitudinal geometry obeys

$$
 \partial_{\log t}\langle\lambda\rangle
 =\langle (\partial_{\log t}P)^2+t^2 P_\theta^2\rangle .
$$

Thus spatial wave power contributes to the expansion. See [the exact periodicity condition](GOWDY.md#which-part-of-the-metric-is-kept). The local gauge constraints are solved before quantization. The [reparametrized reduced time constraint](GOWDY.md#quantum-comparison-on-the-constrained-sectors) is $W(-i\partial_\tau)W^\dagger$ with $\tau=\log t$ and $W$ multiplication by the unitary spectator propagator. Averaging after conjugation selects the zero Fourier fiber in $\tau$. Averaging rigid angular translations independently selects total translation charge zero. The data norm on this kernel is the positive physical norm. The quantization, measure and reduction are choices. This does not construct an inner product for arbitrary unreduced gravity.

Take either fixed clock occupation pattern $k=1,2$ of [the earlier comparison](GOWDY.md#two-clock-branches-that-cannot-fail-together). Use $t_*=1$, the increasing zero of A in both preparations, corresponding to the decreasing zero of B for $k=1$ and the increasing zero for $k=2$. At this event, let $Z_n$ be the complex $n$th Fourier coefficient of the measured field $\phi=\sqrt p(P+\log(pt))$ for each $n>0$. The origin of $\theta$ is unobservable. Pair the modes $(3,4),(5,6),\ldots$ up to any finite number of pairs. For each consecutive pair $(n,n+1)$ record, in turns,

$$
 x=\frac{(n+1)\arg Z_n-n\arg Z_{n+1}}{2\pi}\pmod 1.
$$

Translations cancel. The companion angle $(\arg Z_{n+1}-\arg Z_n)/(2\pi)$ advances under translation. The integer two-angle change of variables has determinant one. Take data independent of each companion angle. This puts each pair separately in the neutral sector, so tensor products of these records satisfy the global constraint. Choose smooth normalized radial packets compactly supported away from zero. The angular data for each pair then have the ordinary $L^2$ product with measure $dx$ obtained from the polar coordinates of the finite oscillator system. The remaining modes may be in any normalized neutral state independent of these pairs.

All the displayed angle projectors are multiplication by indicators at one event. They commute, including across banks. Observers can reconstruct those same readings at a later clock mark by transporting the detector. For each chosen mode this uses its field value and conjugate rate there and the inverse linear evolution to $t_*$. In the unreduced oscillator space the recovered coordinate quadratures commute. Form their joint spectral measure there. Retain the translation-invariant relative-angle bins, restrict their projectors to the neutral sector and transport these projectors by conjugation. Individual charged quadratures are not physical readings on that sector. Knowing only two separate marginal laws of field and momentum would be insufficient. The registers are disjoint **in mode space**. No spatial locality, cost-free decoding or autonomous creation of copies by the free evolution is assumed.

## One comparison on the scale

Specify the smooth positive speed $v(x)=1/(1+\tfrac35\cos 2\pi x)$ on the circle. Its travel coordinate, with one circuit equal to one, is

$$
 s(x)=\int_0^x\frac{dy}{v(y)}
     =x+\frac{3}{10\pi}\sin 2\pi x .
$$

This speed describes a transformation of the detector scale. It is unrelated to elapsed cosmic time. Let $F$ be the orientation-preserving map with $s(Fx)=s(x)+\alpha\bmod1$, for the single step $\alpha=(\sqrt5-1)/2$. It acts on wave functions by unitary coordinate change, $(U_F h)(x)=\sqrt{(F^{-1})'(x)}\,h(F^{-1}x)$. This factor is fixed by the physical product. Equivalently the generator of the flow is the symmetrized angular momentum $(v p_x+p_x v)/2$, unitarily equivalent in the $s$ representation to $-i\partial_s$. It acts within each neutral angular space. The map is specified independently of the probability assignment.

Use one pointer $x_0$ and $J\ge1$ copies $x_1,\ldots,x_J$. Write $s_a=s(x_a)$. Choose $0<\delta<1/4$ and a real nonnegative amplitude $g\in H^1$ of unit $L^2(ds)$ norm supported within circular distance $\delta$ of zero. For example, on the centered circle take

$$
 g(u)=\sqrt{\frac{315}{256\delta}}\,(1-u^2/\delta^2)_+^2 .
$$

The angular part of the physical preparation is

$$
 \Psi(x_0,\ldots,x_J)=
 \prod_{a=0}^J\sqrt{s'(x_a)}\;\prod_{a=1}^Jg(s_a-s_0).
$$

This is a preparation of correlated geometric readings, with arbitrary finite redundancy. Its first angular derivatives are square integrable. The number of modes and their angular resolution cost resources. Normalization follows by changing variables to $s$ and integrating the relative coordinates. In those variables the wave function depends only on differences. Hence the simultaneous action of the **one fixed step** on all pointers leaves the physical vector invariant. For each pointer $a$, elementary integration, with no probabilistic interpretation yet, gives

$$
 \frac{\|P_{a,I}\Psi\|_{\rm phys}^2}{\|\Psi\|_{\rm phys}^2}
 = |s(I)|
$$

for any half-open angle arc $I$. The length on the right means the positive circular length. The state symmetry extends to physical histories by conjugation with $W$. The corresponding operator commutes with the reparametrized constraint in the history representation.

## What is assumed about probabilities

* Within the joint pointer records use normalized, nonnegative, finitely additive probabilities on finite partitions and their coarsenings. Summing the outcomes of a finer readout to tally a retained bin should give its original frequency. No incompatible measurement is included.
* An impossible **joint record** has zero weight. We need this only to exclude readings outside the prepared support when assessing how well the copies agree.
* For every single-pointer arc, equivalent relabelings under the simultaneous step have probabilities differing by at most $\epsilon$. For exact covariance $\epsilon=0$. This assumes that the demonstrated preparation symmetry transfers to frequencies under this specified change of detector. The transformation changes the measurable phase record. It is a physical symmetry postulate distinct from invariance under changing the time description.

The first and third conditions alone give the marginal probabilities. They are testable as relations between tallies on identical preparations. Finite data would require separate statistical uncertainty estimates. For a single finite certificate only finitely many arcs are needed.

## A finite certificate and its limit

For any arc $I$, any one pointer, and a Fibonacci denominator $q\ge2$,

$$
 \left|\Pr(x_a\in I)-|s(I)|\right|
 \le \frac{2}{q}+\frac{\lfloor q^2/4\rfloor}{q}\epsilon .
$$

To see this, write $A=s(I)$ and let $\nu$ be the assigned marginal in that coordinate. Use $q$ consecutive integers $j$ centered at zero, with $\max|j|\le q/2$. Repeated single-step comparisons give $|\nu(A+j\alpha)-\nu(A)|\le |j|\epsilon$. The mean absolute index is $\lfloor q^2/4\rfloor/q$.

For consecutive Fibonacci integers $p,q$, $\gcd(p,q)=1$ and $|\alpha-p/q|<1/q^2$. Indeed $F_n\alpha-F_{n-1}=(-1)^{n-1}\alpha^n$ and $F_n<\alpha^{-n}$ by induction. The $q$ shifts by $jp/q$ form an equally spaced grid. Replacing them by $j\alpha$ moves each point by at most $1/(2q)$. For **every** possible pointer value the count of shifted arcs containing it differs from $q|A|$ by at most two. Enlarge and shrink the arc by $1/(2q)$ at each end and use the grid count, which differs from length times $q$ by at most one. Taking the finite weighted sum of this pointwise inequality needs only the common partition by the shifted endpoints. Combining the two estimates proves the certificate.

Thus exact symmetry forces the squared physical norms for every arc and hence every finite union. No assumption of probability continuity is needed. For small defects take $q$ of order $\epsilon^{-1/2}$ to get error of order $\sqrt\epsilon$. This is elementary irrational rotation counting, related to the [Denjoy–Koksma bound](https://www.math.stonybrook.edu/~jack/DYNOTES/dn15.pdf). Its use here ties a single preparation symmetry to the recorded geometry.

**Sharp order for the stated tests.** For an odd Fibonacci denominator $q$ replace the joint assignment in the $s$ variables by

$$
 [1+c\sin(2\pi q s_0)]\prod_{a=1}^J|g(s_a-s_0)|^2\,ds_0\cdots ds_J,
 \qquad 0<c\le1.
$$

It is positive, normalized, supported on the same records and can be transported identically across clocks. The single-arc defect of the first marginal is at most $2c|\sin(\pi q\alpha)|/(\pi q)\le2c/q^2$ by integrating the sinusoid. The other marginals are translates averaged against the copy kernel, so have no larger defect. Yet the first half-circle differs from its squared norm by $c/(\pi q)$. Thus the exponent cannot improve, even for one fixed arc, for the stated approximate symmetry on individual arcs. A stronger test comparing every union at the same tolerance could behave differently. If the exact step were rational, a nonconstant periodic density of the corresponding frequency could pass even the exact single-step test.

## How accurate are the records?

Let a reader report one of $m$ consecutive angle bins. All copies have $d_{\rm circ}(s_a,s_0)\le\delta$ on the prepared support. If the first pointer is farther than $\delta$ from all boundaries, every bank returns its bin. For exact symmetry the probability that **any** copy disagrees is at most $2m\delta$, independent of $J$. With the finite certificate add at most $m$ times its right side, using the union bound on the $m$ boundary arcs. No independence of the errors was used.

There is also a direct check of reduced coherence in the physical product. Trace out even one copy in the neutral tensor product. With $y$ its $s$ coordinate the reduced operator has the integral representation $\rho=\int_0^1|\psi_y\rangle\langle\psi_y|\,dy$, where each remaining vector has norm one and support in $d_{\rm circ}(s_0,y)\le\delta$. Consequently the off-diagonal kernel between sets farther apart than $2\delta$ vanishes. Let $\mathcal D$ discard the off-diagonal blocks of pointer zero in the specified bins. Then

$$
 \tfrac12\|\rho-\mathcal D\rho\|_1\le 2m\delta.
$$

Indeed each integrand is unchanged outside the boundary neighborhoods. Inside those neighborhoods the half trace norm is at most one. If every bin has $s$ length at least $2\delta$, each affected packet intersects at most two bins up to null sets. Its off-diagonal part then has half trace norm $\sqrt{p(1-p)}\le1/2$, where $p$ is the squared norm in the first bin. This improves the bound to $m\delta$. These are Hilbert space estimates. They do not invoke a probability rule on arbitrary effects.

**Clock control.** In the shared clock domain the [unitary switch](GOWDY.md#quantum-comparison-on-the-constrained-sectors) transports the preparation, the step, and the bins together. Each harmonic pair evolves independently in the areal parameter, preserving its translation charge. At fixed clock occupation the transport factors by the chosen mode pairs and the remaining modes. Hence the norms, support comparisons, symmetry tests and reduced-coherence bounds are unchanged when expressed in the transported detectors. Comparing a raw instantaneous angle at two different crossings need not have any of these properties.

## What is still ambiguous under the single-pointer test?

The assigned **joint** distribution of the relative errors is not fixed. For example substitute any other normalized density on a smaller allowed neighborhood, absolutely continuous with respect to $|g|^2$, for one relative-coordinate density in the joint assignment. Its marginals stay uniform in $s$, its impossible events retain zero probability and the simultaneous step remains a symmetry. This changes the chance that a specified discrepancy falls within a smaller tolerance. Similarly the symmetry acts separately in the two clock-occupation sectors. A mixture of sectors with any weights passes the fixed-sector tests. Comparing sector weights or deriving the joint probabilities would need an additional comparison. If even single-arc covariance is dropped, the sinusoidal alternative above already gives differing one-pointer answers.

## A stronger comparison that fixes the entire joint record

Here is a variant if one may prepare a small background tail and compare **joint** bins under a different command. Choose $0<\gamma<1$ and replace $g$ in the preparation by the positive square root of
$\rho_\gamma=(1-\gamma)|g|^2+\gamma$.
Use coordinates
$$
 z_0=s_0,\qquad z_j=G_\gamma((s_j-s_0)\bmod 1),\qquad
 G_\gamma(u)=\int_0^u \rho_\gamma(v)\,dv .
$$
The coordinates are computed from the same commuting readings and are invertible modulo one. The background tail keeps the change and its inverse regular. By its Jacobian the angular wave function in these coordinates is the constant one. This statement uses the induced Hilbert product. It does not yet assign any measured frequencies.

On this preparation make one new symmetry assumption. For joint rectangular bins in $z$, relabeling by the one fixed translation $z\mapsto z+(r,r^2,\ldots,r^{J+1})$ preserves the assigned probabilities, where $r=2^{1/(J+2)}-1$. This command is a joint operation on the recorded angles. It need not be available to observers restricted to separate devices. Its pullback with the square root Jacobian is a unitary fixing the physical preparation, since it is translation in the constant representation. In the original angles its definition uses the specified error profile explicitly. The relabeling uses the full squared-amplitude profile to set the scale. Invariance of recorded frequencies under that operation is a separate physical premise. Gauge equivalence alone cannot establish it.

To see that this one assumption suffices, the algebraic degree of $r$ is $J+2$ by Eisenstein at two for $X^{J+2}-2$ and a rational shift. Every nonconstant integer Fourier character therefore picks up a phase different from one. A normalized positive finitely additive assignment on rectangles integrates their step functions with norm one. This integral extends by uniform approximation to continuous functions. Translation invariance forces the integral of each nonconstant character to vanish. Trigonometric polynomial approximation then gives the ordinary uniform integral for every continuous function. Squeezing a rectangle between continuous bounds of arbitrarily close integral proves its uniform volume rule even without countable additivity. The same squeezing works for finite joint bins of the original angles, since their transformed boundaries have zero volume and the instruments use the same records. Thus *all* their joint weights equal the squared physical norms, including probabilities for small copy discrepancies. No assertion on other observables enters the proof.

With these weights the probability of any copy crossing a boundary of the wrong bin is at most $2m\delta+J\gamma$ by a union bound. The trace estimate also persists. The overlap in the angular Hilbert product of the two normalized preparations is at least $(1-\gamma)^{J/2}$ by pointwise comparison of the amplitudes. Their pure-state half trace distance is at most $\sqrt{J\gamma}$. Partial trace and discarding off-diagonal blocks are trace norm contractions on Hermitian operators, so the earlier half trace bound increases by at most $2\sqrt{J\gamma}$. The sharp square-root **symmetry** estimate above is for the single-pointer test only. This joint variant assumes exact covariance.

## Scope and precedents

[Chataignier, Kiefer and Tyagi, §2](https://arxiv.org/abs/2503.10752) use stabilizer invariance and additivity. [Qian's accepted PCR-13434, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/gravitation/PC-003481-internal-clock/proof.md) gives a coupled finite model and uses Gleason on physical projectors. Here a restricted set of physically specified angle records in a nonlinear, symmetry-reduced geometry admits a quantitative uniqueness test with one particular stabilizer. This trades breadth of the conclusion for fewer probability assumptions. The copies are deliberately prepared. We establish agreement and loss of coherence for the indicated readings, leaving the origin of this preparation, a semiclassical limit for the whole metric and the microscopic realization of the instrument open.

[Replay](records.py) with Python 3.10 or later. It checks the neutral angle construction, pointer normalization, a finite arc certificate, the sharpness family, and a finite packet check of the reduced coherence bound. The joint variant is established by the character argument.
