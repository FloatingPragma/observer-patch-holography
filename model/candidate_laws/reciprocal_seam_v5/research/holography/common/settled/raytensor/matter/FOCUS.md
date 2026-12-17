# A clock and three light beams test the nonlinear response

**Result.** Under the [canonical scalar hypothesis](README.md#2b--a-dynamical-completion-and-its-limitation), light from O passes a relay P and ends at Q. Compare the direct pencil with two pencils covering the consecutive legs. The measured clock ratio at P converts the two lengths to the same normalization. In a matched field reversal the sum is at least the direct length. One more interior mark gives a **strict quantitative bound**, using no assigned affine distances. For the proposed cubic the first nonzero excess is determined by the clock shift alone and the observed split fraction. An unchanged canonical geometry plus the same conformal rulers fails this test.

[Calculation](focus.py) · [Independent Jacobi integrations](test_focus.py) · [Clock and solid-angle convention](../cone/optics.py)

## 2a · Source readings and a reserved optical comparison

Use the Level 202 World opening, fork 204, job 20261216-v5-r13952-02, seed 2026120202, shot 0. [Manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The [follow-up counts](../receipt.json) are simulations. For the zero pilot H (1600534556) compares the D/B activations (1600534782, 1600534777) on the two interventions. Use the [pairing reader](pairing.py) for the rest bank and two independent tilted banks with spatial normals $\pm(3/4)e_Y$. Denote the three measured pole contrasts $6F(0)$ by $t_0,t_+,t_-$. In the common tensor calibration the forecast input along $k=(1,\pm e_Y)$ is
$$
 q=T(k,k)=\tfrac89(t_++t_-)-\tfrac{16}9 t_0
       \ \pm\ \tfrac8{15}(t_+-t_-).
$$
This follows by expanding the two contractions with temporal component $5/4$. For the sharp source it gives $(1\pm4/5)^2$ in the ideal model. For the independent fair pair it gives one even though the rest labels alone have no response. The tilted comparisons distinguish this from zero stress.

**Independent input check.** The [raw Y-axis records](../clockpath/receipt.json) at the two opposite heralded starts give means .800002 and −.800008. In the sharp preparation take the first mean, and in the independently randomized pair take their average. With that input $m$, the separate forecast $(1\pm m)^2$ lies within the four tilted-count intervals below. In particular the two sharp intervals from raw signs are $[3.23979,3.24022]$ and $[.03997,.04003]$. Apply Hoeffding half-width $\sqrt{60/n}$ to each individual mean, $n=2^{34}$, extra failure probability at most $4e^{-30}$. This comparison uses the same polarization grammar and independent simulated follow-up banks. The optical forecast below retains the wider tilted-count bounds.

The **additional** experiment would place matched emission, relay and reception records O,P,Q on the same null generator. These are roles to establish from the records. No identification of those roles with the fork homes follows from their addresses or the controller. Use matched nearby pulses to measure
$N_{ij}=d\tau_j/d\tau_i$, and a pencil of nearby directions to measure
$A_{ij}=dA_j/d\Omega_i$, proper receiving screen area per emitted solid angle. The relay launches a fresh pencil along the continued ray. Measure proper rates on the common ray, with the same emitter and receiver velocities used for both area and pulse comparisons. Each comparison is local in emission time. There is no supplied universal time. Neither a sequence of offer counts nor the [electric phase](../clockpath/README.md) has provided these optical comparisons.

## 2b · Removing the conformal rulers

Suppose the two interventions prepare solutions $(\hat g,+\phi)$ and $(\hat g,-\phi)$ with matched events, velocities and pencils. The potential is even, so opposite scalar initial data with identical canonical metric data permit this pairing. **Parity of the controller alone does not imply parity of the solutions.** By the proposed coupling $g_\pm=e^{\mp\phi/2}\hat g$,
$$
 A^\pm_{ij}=e^{\mp\phi_j/2}\hat A_{ij},\qquad
 N^\pm_{ij}=e^{\mp(\phi_j-\phi_i)/4}\hat N_{ij}.
$$
Null curves and local angles are conformally invariant. The endpoint area and proper intervals acquire precisely these factors [Yoo and Scaccabarozzi, §4.2](https://arxiv.org/pdf/1606.08453#page=13). Thus define the **measured** quantities
$$
 d_{ij}=(A^+_{ij}A^-_{ij})^{1/4},\quad
 n_{ij}=(N^+_{ij}N^-_{ij})^{1/2},\quad
 W_{ij}=2\log(N^-_{ij}/N^+_{ij}).
$$
These recover the canonical area distance, canonical clock ratio and $\phi_j-\phi_i$ exactly. A first check for two endpoints M,P illuminated by O is
$$
 W_{MP}=\log(A^-_{OP}/A^+_{OP})-\log(A^-_{OM}/A^+_{OM}).
$$
Use $N_{MP}=N_{OP}/N_{OM}$ on the same train of pulses. The test below uses geometric means to predict an even response from an odd clock ratio.

## Exact bound without an affine ruler

Put $a=d_{OP}$, $b=n_{OP}d_{PQ}$, $c=d_{OQ}$. Assume a regular cone with no conjugate points on any subsegment. Then
$$
 Z=\frac{a+b}{c}-1\ \ge 0.
$$
With a mark M strictly between O and P, if $c>a$, the stronger prediction is
$$
 \boxed{\displaystyle Z\ \ge\
    \frac{(1-a/c)\,W_{MP}^2}{2\log(a/d_{OM})}} .
$$
Unknown units cancel. The result allows arbitrary Weyl shear.

**Proof.** For the calculation use a canonical affine parameter normalized to unit photon frequency at O. Since the frequency at P is $1/n_{OP}$, the Jacobi distance with derivative one at P in the common parameter equals $b$. For a vertex pencil, $\hat R_{kk}=(\phi')^2$ by the canonical equation, independently of the scalar potential. Before focusing, the area distance $D=\sqrt{\det J}$ in an orthonormal transported screen satisfies
$$
 D''=-[(\phi')^2/2+|\sigma|^2]D,\qquad D(0)=0,\quad D'(0)=1.
$$
Here $|\sigma|^2$ is half the trace of the squared traceless optical matrix. This is the [Sachs equation, Fleury, Larena and Uzan, (2.17)–(2.19)](https://arxiv.org/pdf/1508.07903#page=7). In particular $D'\le1$, $D\le\lambda$.

At P let $J_1,J_2$ be the Jacobi matrices based at O and Q respectively, each with unit initial derivative **towards P**. The two symmetric optical matrices are $S_i=J_i'J_i^{-1}$ with the same respective senses. Constancy of the Wronskian for a symmetric tidal matrix gives
$$
 J_{OQ}=J_2^\top(S_1+S_2)J_1.
$$
Indeed the Wronskian equals the left side at Q. The same argument with vertex at P gives reciprocity, hence $\sqrt{\det J_2}=b$. The sum is positive definite near O by its positive pole, and nonsingular everywhere by the displayed identity. The determinant bound for two positive eigenvalues gives
$$
 c\le ab\,\operatorname{tr}(S_1+S_2)/2=bD'_1(P)+aD'_2(P)\le b+a .
$$
For $c>a$, $D'_1(P)\ge(c-a)/b>0$. By concavity this also holds along OP. Thus $\int_M^P 1/D_1\le b\log(a/d_{OM})/(c-a)$. Finally $a+b-c\ge b(1-D'_1(P))\ge(b/2)\int_M^P D_1(\phi')^2$. Apply Cauchy–Schwarz to the scalar difference. This also proves strictness whenever $W_{MP}\ne0$.

**Resolution.** Given positive interval endpoints for $a,b,c,d_{OM}$, a conservative upper bound for $Z$ is $(a_{hi}+b_{hi})/c_{lo}-1$. Compare it with the lower bound above using $a_{hi}/c_{lo}$, $a_{hi}/d_{OM,lo}$ and the smallest absolute clock contrast allowed by the intervals. Require the ordered distances before invoking the strict bound. If every $d,n$ has absolute log error at most $h$, then $1+Z$ has absolute log error at most $3h$. To separate zero from a specified positive $Z_*$ for all such errors, $6h<\log(1+Z_*)$ suffices. At a putative $Z_*=8.26\cdot10^{-7}$ this requires roughly $1.37\cdot10^{-7}$ precision on each derived factor. No such resolution has been established on the fork.

**Breaking control.** Keep the same endpoint conformal factors but remove canonical focusing entirely. Then $Z=0$ at all radii even though the first clock/area check still passes. For $\phi=.4(\lambda^2+.17)$ on $0,.2,.4,.8$ the bound requires at least .000831 in that control. Direct Jacobi evolution with the scalar term and a rotating traceless tide gives $Z=.006580$ against the measured lower bound .000825. These are tests of the equations along a ray. They do not construct a nonlinear bulk solution.

## A sharper small-signal prediction

Assume a smooth family with the de Sitter reference, vanishing first canonical metric variation up to a coordinate change, and the [specified scalar](README.md) $\dot\phi=g\,s(B^2-\delta/7)$, $g=4\alpha/7$. Along a generator through the pole, $X=O+\lambda k$, $s=1$, $B=\lambda p(k)$, $q=p(k)^2$. Thus $\dot\phi'=2gq\lambda$. The constant for the independent fair mixture drops out. The background shear vanishes, and first-order Weyl curvature is zero. The unknown second-order Weyl field cannot enter the squared shear at this order.

On a segment $[l,h]$ in the common affine normalization, integrating the optical equation twice gives the **coefficient of $\epsilon^2$** in the distance loss at fixed endpoints,
$$
 2g^2q^2\int_l^h(h-z)(z-l)z^2\,dz .
$$
For the full interval of length $L$, the fractional canonical **area** deficit is $\epsilon^2g^2q^2L^4/5+o(\epsilon^2)$. With $x=a/c$ subtract the two leg losses from the full loss and divide by $c$. Zeroth-order affine lengths cancel for any split, including a moving relay. Since $W_{OQ}=\epsilon gqL^2+o(\epsilon)$, the held relation is
$$
 \boxed{\displaystyle Z=\frac{x(1-x^3)}6 W_{OQ}^2+o(\epsilon^2)}.
$$
Thus a midpoint gives $7/96$ times the squared clock signal. Neither the field normalization nor the affine length enters this last prediction. A free first-order gravitational wave could add shear. Without the canonical field equation, matching the conformal clock signals alone does not give the quadratic coefficient.

For illustration take $\alpha=1/(3\pi)$, $\epsilon=1/36$, reference $L=.8$ and a midpoint. The following are **leading terms** from the actual counts. The radius and matching are hypotheses. No finite-amplitude remainder is bounded.

| Source and bearing | Inferred $q$ | Forecast $W_{OQ}$ | Forecast $10^6 Z$ |
|---|---:|---:|---:|
| Sharp +Y | 3.123 to 3.371 | .003366 to .003633 | .826 to .963 |
| Sharp −Y | −.074 to .175 | −.000080 to .000188 | 0 to .00258 |
| Independent fair +Y | .876 to 1.125 | .000944 to .001212 | .0650 to .108 |
| Independent fair −Y | .864 to 1.113 | .000931 to .001200 | .0633 to .105 |

Use the [paired Bernstein bounds](PAIRING.md) with exponent 30 after combining each linear contrast, four two-sided tests, total sampling failure probability at most $8e^{-30}$. Allow zero on squaring intervals crossing zero. Hardware, geometric and gain errors are separate. No optical data entered the forecast.

## Consequence for entropy

At fixed canonical affine length the weighted area $e^{\phi/2}A_{\rm obs}$ contracts at second order whenever $q\ne0$. For a single accepted [journal](../SCREEN.md) with active fraction $1/2+\epsilon j$ the entropy in nats is $h(1/2+\epsilon j)+(1/2+\epsilon j)\log2$. Its even change is $-2\epsilon^2j^2+o(\epsilon^2)$. Hence a positive weighted sum of these two particular terms cannot stay constant through second order. The independent fair preparation already has $j=0$ at rest and positive predicted focusing. First-order stationarity does not require such constancy. A fixed-affine cone cut, a fixed-volume spatial ball and unweighted measured area are different comparisons. The latter two have additional displacement or field terms that this argument does not fix.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -Werror -m "$m.focus"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_focus"
~~~
