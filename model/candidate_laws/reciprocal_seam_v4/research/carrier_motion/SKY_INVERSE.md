# Can the observers recover each direction from one scalar?

**Yes, for the selected currents on the full positive delay line.** An observer can recover them from scalar tests arbitrarily close to the centre of the patch. This needs access to progressively longer histories. On twelve discrete directions, eight settings per comparison suffice with a known pulse end. Without that end, different directional responses can give identical scalar records throughout a bounded window.

[Original survey](README.md#can-port-counts-and-field-pulses-predict-all-36-colour-ranges) · [Counts](sky_corner.json) · [Inverse](sky_inverse.py) · [Comparison](sky_inverse.json) · [Independent checks](test_sky_inverse.py)

## 2a · What the receivers measured

Use Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the contacts. The [earlier surveys](compass_signals.json) and this experiment are simulated follow-ups. P (1549354416) hosts the instrument. Teams P and T (1549365880) use their separate port labels at P. The known one-exposure counts identify the slow triplet, with the [four possible scalar products](../../../../../Lean/Screen/PortGramRepairBand.lean) resolved to .00012. Each team uses the nearest allowed value. The first charge movements and field responses identify the three ports toward K,V,W.

On a fresh copy choose one of the twelve starting ports uniformly. Let one stock evolve for five coherent exposures on P's all-open clock, with no intermediate read. Record a hit at a single terminal port selected by a lottery. For starting port $j$ let $s=m+n_j\cdot y$ where $n_j$ is its unit direction. The weights for the ports toward K,V,W are $\max(0,1-|s-k|)$ at $k=4,5,6$ respectively. Unused probability gives a miss. Only the hit bit goes into the scalar count. These knots are supplied settings. The five exposures are local bookings. There is no identification of a knot with proper time or the flight time to another station.

Write $J_j(k)$ for the probability of a hit under direct launch and detection, with linear interpolation and zero outside $(3,7)$. This lottery measures $F(m,y)=\sum_j J_j(m+n_j\cdot y)/12$. The reader uses neither the gate nor the directly addressed counts. The only information about the temporal shape used by the inverse is that three subsequent samples vanish.

### The eight settings

Target port $i$. For each $t=-1,-1/\sqrt5,1/\sqrt5$, let $T_t$ shift $(m,y)$ by $\delta(-t,n_i)/(1-t)$. Take all subsets of the three shifts, starting at $(m,0)$. They stay inside $m>|y|$ if $m>3\delta>0$, since $\sum_t(1+t)/(1-t)=3$. The eight measurements are combined with alternating signs.

$$
12\left[\prod_t(T_t-I)F\right](m,0)
   = \Delta_\delta^3 J_i(m), \qquad
\Delta_\delta f(s)=f(s+\delta)-f(s).
$$

Every other port $j$ has $n_j\cdot n_i=t$ for one factor and its argument is unchanged by that shift. At $i$ each shift advances the argument by $\delta$. If $J_i$ vanishes at the three samples starting at $m+R\delta$, summing backwards gives

$$
J_i(m)=-\sum_{r=0}^{R-1}\binom{r+2}{2}\Delta_\delta^3 J_i(m+r\delta).
$$

For this test $\delta=1$ and $m=4,5,6$. Each team records $12\times3\times8$ counts and checks against 36 fresh directly addressed counts. For $2^{44}$ independent trials per count, the chance of any error above $10^{-6}$ among all 648 frequencies is below $10^{-12}$ by the bounded Bernoulli tail and a union bound, allowing $10^{-12}$ for numerical rounding per probability. This is conditional on registration and the specified apparatus. The worst amplification is $12\cdot8\cdot(1+3+6)=960$. All 72 directly addressed frequencies differ from the corresponding predictions by less than .000024. The [spectral check](test_sky_inverse.py) gives minimum separation above .019 between any two true profiles in at least one reading.

## 2b · What the two teams agree on

The three shared exits span the triplet. Matching each port by its three scalar products gives a unique permutation between the surveys. The recovered profiles agree to .000033. Exchanging the names K and V in that correspondence preserves all angular products but gives a discrepancy above .577. The agreement concerns the nominated readings on this aperture. Calibrating the delays as common events and the gain as physical clock and range units remains a separate requirement.

**Why a bounded window matters.** Put $a_j=(5u_j^3-3u_j)/2$ with $u_j=n_j\cdot n_0$. Opposite ports cancel its zeroth and second angular moments. Its first moment vanishes since $a_j=-u_j$ off the selected axis and $\sum_j n_jn_j^\mathsf{T}=4I$. On $0<s<10$ compare responses $1/2$ and $1/2+a_js^2/200$. They give the same scalar at every cut confined to that window. At the selected port and $s=6$ they differ by .18. Enforcing a common blank starting at seven breaks this example. Polynomials in direction of degree at most two span only nine rows. At degree three $(1+u)(5u^2-1)/8$ selects one port exactly. This establishes the minimum degree within polynomial separation.

## The continuum inverse on a single scalar sector

Use the [positive cuts and ordered current covariance](../../../../../paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex) of Proposition `prop:inside-sky` and one real current per direction. Assume its regular Gaussian Weyl representation, access to arbitrary real smooth compact tests on $m>|y|$, and known smooth positive gain $A$. Compare

$$
F(m,y)=\Phi(m,y)/A(m,y)=\int J(n,m+n\cdot y)\,d\nu(n),
\qquad d\nu=d\Omega/(4\pi).
$$

**Claim.** The closed real test space in the current fluctuation norm is exactly that of the selected currents on $s>0$. Consequently the two families generate the same von Neumann algebra in this representation.

For a real spacetime test $h$, the current test is $\int h(s-n\cdot y,y)\,d^3y$, smooth with compact support in $s>0$. Conversely, for $|\alpha|=\ell$ and $g$ smooth of compact support in $m>0$, smearing $\partial_y^\alpha F(m,0)$ by $g$ gives the current test $(-1)^\ell n^\alpha g^{(\ell)}(s)$. This derivative can be read in the norm

$$
\|b\|^2=\int d\nu\int_0^\infty k\,|\widehat b(n,k)|^2\,dk.
$$

Use spatial mollifiers shrinking to zero followed by finite differences, all within the cone. The Fourier multipliers of normalized nonnegative mollifiers have modulus at most one, and the difference factors have product bounded by $k^\ell$. Rapid decay of $\widehat g$ gives convergence.

For an arbitrary real $f$ smooth of compact support in $(0,\infty)$, set $M_j=\int s^jf(s)\,ds$. Choose real smooth $\rho_j$ supported compactly in $(1,2)$ with $\int u^p\rho_j(u)\,du=\delta_{pj}$ for $0\le p,j<\ell$. Invert the moment matrix of monomials against a nonzero nonnegative smooth bump there. It is positive definite by integration of the squared polynomial. Then

$$
f_R(s)=f(s)-\sum_{j<\ell} M_j R^{-1-j}\rho_j(s/R)
$$

has its first $\ell$ moments zero. Integrating $\ell$ times from zero yields a smooth compactly supported primitive on the positive half-line, since the entire polynomial tail vanishes. Dilation preserves the displayed current norm, so $\|f-f_R\|\le\sum_{j<\ell}|M_j|R^{-1-j}\|\rho_j\|\to0$. Thus $n^\alpha f$ is accessible in the closure. Real spherical harmonics are restrictions of polynomials, and their finite sums with these temporal tests are dense by angular projection in the norm above. Strong continuity of the Gaussian Weyl operators gives the algebra claim.

### Exactly which readings do observers share?

Identify the currents in one vacuum bosonic Fock representation. Register each observer's bearing map, delay unit and centre on the same records. After the rotation and change of units, let the finitely many patches be $C_a=\{m>|y+b_a|\}$, including $b_1=0$. In common coordinates each observer's ray delay is $s+n\cdot b_a$, with $s=m+n\cdot y$. Denote the scalar algebra generated by tests in $C$ by $\mathcal A(C)$. Then

$$
\mathcal A\left(\bigcap_a C_a\right)
=\bigcap_a\mathcal A(C_a)
=\mathcal M\left(K\left(\{(n,s):s>\max_a(-n\cdot b_a)\}\right)\right).
$$

Here $K$ takes the closed real current test space on the given region and $\mathcal M$ generates its Weyl von Neumann algebra. Thus every operator in the common algebra is available in the closure of tests made inside the overlap.

First, the ray inequality is necessary for any point on a common cut. To prove sufficiency for tests, centre the derivative experiment at any fixed $Y$. With $M(Y)=\max_a|Y+b_a|$ the preceding argument applies to $m>M(Y)$ in an arbitrarily thin tube about $Y$. In the current test, translation of its time argument by $n\cdot Y$ preserves the norm. Hence all tests supported in $s>M(Y)+n\cdot Y$ are recovered. These open regions cover the common ray domain. For a given $n$, take $Y=-Rn$ and use

$$
\lim_{R\to\infty}\left[M(-Rn)-R\right]=\max_a(-n\cdot b_a).
$$

Split any compact test by a finite smooth partition of unity on this cover. The first and last algebras in the display coincide.

Second, write $D_a=\{s>-n\cdot b_a\}$. The intersection of the spaces $K(D_a)$ equals $K(\bigcap_a D_a)$. Partition directions measurably according to which threshold attains the maximum, breaking ties by index. Projecting to each sector contracts the current norm. For a vector in every $K(D_a)$, approximate its sector $a$ projection by projecting smooth compact tests from $D_a$. Each such test has a strictly positive margin in the time inequality. By continuity the margin suffices for every other inequality on a neighbourhood of the closure of that sector. Approximate its indicator in angular $L^2$ by smooth functions supported in this neighbourhood. Multiplying the fixed test by these functions converges in the current norm because its temporal norm is uniformly bounded in angle. Thus each projection belongs to the common space. Sum the projections and use the trivial reverse inclusion. [Araki's lattice theorem, in Dereziński, Theorem 54(5)](https://arxiv.org/pdf/math-ph/0511030#page=65) carries this equality of closed real spaces to the claimed intersection of algebras.

### Scope

The auxiliary corrections can reach arbitrarily large $m$, the early end on a clock oriented as $-\log m$. The overlap proof can require arbitrarily large displacements. Access to the scalar as a family of ordered tests is essential. A list of covariance values alone does not implement the Weyl operators. The [global Maxwell inverse](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex) instead uses two polarizations and all spacetime tests. The scalar here leaves the unused polarization and independent surface filters undetermined. Any known positive smooth gain gives the same test closure, including constant gain and $A=m$. Distinguishing their physical metrics requires the independent clock and gain comparisons. This establishes no source response to matter. The finite lottery tests the directional cancellation only.

## Replay

From the research checkout, use the mounted archive for the first check. The rest use deposited data.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.compass_source" --verify
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_corner.py --rer . --verify
.venv/bin/python -B -m "$m.sky_inverse" | cmp - "$d/sky_inverse.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_inverse.py"
~~~
