# Can the observers measure the vacuum scale?

With one unknown rate per observer, [24 two-launch readings on five clocks](../radar/ISOTROPY.md) recover the constant-curvature test and, on nonzero shared planes, the relative clock rates. The comparison includes an explicit non-de Sitter geometry with the same central radial echoes.

**Result.** One proper area comparison and one mean clock comparison at the same event give the scalar curvature without choosing a de Sitter radius. The sharp scalar family predicts the same scale for both source signs. It also predicts a directional difference between clocks that survives averaging the two signs. Five matched velocities suffice to test the full constant-curvature condition with no source equation. If independent comparisons have fixed Ricci, three suffice.

[Small-ball proof](POLE.md) · [Paired balance](BALANCE.md) · [Polynomial data](MOMENT.md) · [Exact rank and derivative checks](test_vacuum.py)

## 2a · What would have to be recorded

Use [v5 World fork 204](README.md#2a--what-the-receivers-compare), Level 202 job 20261216-v5-r13952-02, shot 0, [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. H, D and B compare the sharp signs with calibrated direction $u=(3/5,4/5,0)$. The [follow-ups](../receipt.json) give sign records in separate preparations. The [ten frames](../../scopes/Window.lean) specify the relative velocities to test. Their realization as physical frames meeting at one event requires an independent identification.

At that event a freely falling emitter of unit tangent $n$ sends nearby pulses in a parallel-transported unit direction $e$. The receiver holds proper screen area per **emitted** solid angle at $r^2$ for successive pulses. It compares its own proper interval to the emission interval, giving $N$. Independently measure the boundary area $A$ of the spatial exponential ball in the rest plane at fixed proper volume $4\pi\ell^3/3$. Use common length and light-time units. These optical and spatial measurements remain open. A sign, a mask frequency or a scheduled visit alone supplies none of them.

## 2b · Separate the trace and the source before subtraction

Define dimensional readings
$$
 K_n(e)=\lim_{r\to0}(N^2-1)/r^2,\qquad
 C_n=3\,\overline{K_n(e)},\qquad
 D_n=-\frac{15}{4\pi}\lim_{\ell\to0}\frac{A-4\pi\ell^2}{\ell^4}.
$$
Here $C_n,D_n$ denote **raw** coefficients, before the reference subtractions in [POLE](POLE.md#what-each-observer-measures). By its two Jacobi calculations $K_n(e)=R(n,e,n,e)$, $C_n=\operatorname{Ric}(n,n)$ and $D_n=G(n,n)$. The sum of three orthogonal directional readings gives $C_n$. Thus
$$
 \boxed{\quad\kappa=\frac{D_n-C_n}{6}=\frac{\mathcal R}{12},\qquad
 J_n=\frac{D_n+C_n}{2}=
   (\operatorname{Ric}-\mathcal Rg/4)(n,n).\quad}
$$
The first quantity must agree for every normal at a matched event. On all three sharp branches at the pole it equals $1/a^2$ exactly since the effective defect is trace-free. $J_n$ gives their [respective source responses](BALANCE.md) divided by $a^2$. An offset common to the two signs is lost in a signed difference, so first take the raw readings for each sign. A strictly positive interval for $\kappa$ excludes zero scalar curvature. It gives the candidate radius $1/\sqrt\kappa$ in the local units. Bounds $e_C,e_D$ give error at most $(e_C+e_D)/6$ on $\kappa$. This uses no fit to the strength of gravity.

A positive trace can coexist with anisotropic Ricci curvature or a free tidal field. For example take the product of Lorentzian and Riemannian surfaces of constant curvature $3/a^2$. Its Ricci tensor equals $3g/a^2$ since the product connection splits. Every mean clock and area result above agrees with de Sitter. In a product frame the three axial clock coefficients are $(-3,0,0)/a^2$ instead of $(-1,-1,-1)/a^2$. The following measurements decide whether each sectional curvature equals the same $\kappa$.

## Five velocities, or three given Ricci

In each frame use its standard rotation-free boost of the rest axes. For $n=(t,w)$ the three unit axes are $e_i=(w_i,\mathbf e_i+w_i w/(1+t))$. The six settings in order are $X,Y,Z,XY,XZ,YZ$, where a pair denotes the normalized sum. Each reads one linear entry or combination of the symmetric tidal form on the rest space. Opposite directions alone duplicate the quadratic reading.

For unrestricted curvature take **one rest area** $D_0$ plus these 19 clock coefficients. The last column gives ten sufficient clock settings for the separate case in which all ten Ricci components have been independently determined.

| Frame index | Spatial part $w$ | With one rest area | Given Ricci |
|---|---|---|---|
| 0 | $0$ | all six | X, Y, XY, XZ, YZ |
| 1 | $(3,0,0)/4$ | Y, Z, XY, XZ, YZ | Y, XY, XZ, YZ |
| 4 | $(0,-3,0)/4$ | X, Z, XZ, YZ | |
| 8 | $(4,0,4)/7$ | X, Y, XY | |
| 9 | $(0,4,4)/7$ | X | |
| 3 | $(0,3,0)/4$ | | XZ |

**Verification and necessity.** Use the plane order $01,02,03,12,13,23$. A curvature tensor is a symmetric six-by-six matrix with the one relation $R_{0123}-R_{0213}+R_{0312}=0$. Evaluate each row by contracting the matrix twice with $n\wedge e$. The area row is $\sum_{1\le i<j\le3}R_{ijij}$ at rest. With the relation included, [exact rational elimination](test_vacuum.py) gives rank 21 for the first design. The largest absolute inverse row sum omitting the exact relation is $1001/18$. Thus errors at most $\delta$ on the 20 readings contribute at most $1001\delta/18$ to each reconstructed component for the specified frames. Include any boost, direction and extrapolation uncertainties in the input residuals.

For four independent velocities, use them as a vector basis. All their directional clocks together read only entries of the curvature matrix whose planes share a basis index. There are at most 18 such entries. The same upper bound for dependent velocities follows by continuity of minors. All possible area readings add at most one more scalar since $D_n-C_n$ is common. This leaves at least one undetermined curvature component. Hence five velocities are minimal for this class of mean-area and directional clock comparisons.

Given Ricci, only the ten Weyl components remain. Each full tidal form then adds at most five numbers. Two distinct velocities share the sectional reading of their common timelike plane, so together add at most nine. The cumulative ranks including the curvature relation and Ricci are $11,16,20,21$ for no clocks, rest, rest plus frame 1, and all three. The final column attains full rank with ten scalar clock readings. The case of known Ricci requires its own measurements or hypothesis.

A space of constant curvature has $K_n(e)=-\kappa$ and $D_0=3\kappa$. Conversely those values on the first design determine
$R_{abcd}=\kappa(g_{ac}g_{bd}-g_{ad}g_{bc})$ at the event. To conclude local de Sitter geometry impose the test throughout a connected open region with a smooth Lorentzian metric and $\kappa>0$. The contracted Bianchi identity then forces $\kappa$ constant, giving a local space form. Isolated points require a continuation or an error bound between samples. These tests cannot establish a global extension, a horizon or an expanding history. In the same de Sitter geometry the flat slicings with scale factors $e^{t/a}$ and $e^{-t/a}$ have opposite expansion for their respective comoving families. Measure the change of proper volume of the **same identified neighbours** along their clocks to select an expanding congruence.

## A held directional contrast with the sharp source on

The [compact scalar construction](NONLINEAR.md) sets the freely specified transverse trace-free initial tensor to zero. Use its analytic branches near $x=0$, where $x=4\epsilon/(21\pi)$ in the proposed calibration. At the pole O the scalar and its gradient vanish, so the canonical Ricci tensor there is vacuum. The physical conformal factor equals one at O and leaves the Weyl tensor there unchanged. Curvatures below are expressed in radius units.

Let $E_{ij}$ be the electric Weyl tensor $C_{0i0j}$ in the rest frame. The contracted Gauss equation gives $E=(\operatorname{Ric}^{(3)}_{\rm can})_{\rm TF}+O(x^4)$, since the canonical extrinsic curvature is $O(x^2)$ and its products are quadratic. All three calibrations in [BALANCE](BALANCE.md) have $w=1+x^2w_2+O(x^4)$ with the same $w_2$. Their changes in scalar data start at order three. In pole coordinates $(y,s)$ with $s^2=1-|y|^2$, [the polynomial](MOMENT.md#independent-order-two-solution) gives
$$
 w_2=\frac2{1575}+\frac{2(u\cdot y)^2-|y|^2}{525}+O(|y|^4).
$$
The trace-free Ricci variation of $w^4\gamma$ is $-2x^2(\nabla^2w_2)_{\rm TF}$ by direct differentiation. Hence
$$
 E_{ij}=-\frac{8x^2}{525}(u_i u_j-\delta_{ij}/3)+O(x^4).
$$
In either sign the measured directional curvature is $a^2K_n(e)=-1+E(e,e)+(a^2/2)[J_n-J_{\rm spatial}(e,e)]$ at rest, with $J_{\rm spatial}$ the spatial block of the trace-free Ricci tensor. The latter bracket changes sign between paired drives. For any unit $v\perp u$ the held reading is therefore
$$
 \boxed{\displaystyle
 \frac{a^2}{2}\sum_{\pm}\big[K_{0,\pm}(u)-K_{0,\pm}(v)\big]
 =-\frac8{525}x^2+O(x^4).}
$$
The angular mean erases this contrast. Its leading value at $x=1/(189\pi)$ is $-4.32\cdot10^{-8}$. No remainder bound at that drive or such clock resolution is claimed. Pure de Sitter gives zero. The prediction uses the specified compact data with the source present. It is independent of the first-order entropy calibration once $x$ is specified.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_vacuum"
~~~
