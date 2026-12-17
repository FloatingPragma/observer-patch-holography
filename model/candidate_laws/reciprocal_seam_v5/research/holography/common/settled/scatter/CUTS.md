# Two shells, one cut and a radial station

**2a · Equal price, different radii.** The [check](test_cuts.py) uses the [complementary exposures](echo.py) on the [eight enrolled homes](README.md#which-records-are-compared) at v5 World fork 204. Level 202 job 20261216-v5-r13952-02, seed 2026120202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. These are computed follow-up probabilities. Each [word](phase.py) uses the same counts on every link. D and B alternatives enter as the DB and AC differences respectively. Either gives the listed high-bit means, excess action $2k$ across the two shutters and phase $-i$ relative to the even blank. This prices the shutters. Preparation and routing are separate.

| Codes in order | Signed means on the active branch | $r$ | $g_{3/4}(r)$ |
|---|---|---:|---:|
| 3 0 1 1 2 1286 | $(0,0,0)$ | 0 | .451416 |
| 1 2 3 1286 1 0 | $(-1,-1,2)/4$ | $\sqrt6/4$ | .217787 |
| 2 3 0 1 1286 1 | $(-1,-1,0)/2$ | $1/\sqrt2$ | .086114 |
| 1 1286 1 2 3 0 | $(1,1,0)/2$ | $1/\sqrt2$ | .086114 |

**2b · Geometric inversion without a field equation.** Assume a round time-symmetric reference hemisphere of fixed scale $a$, and a spherical first variation. Use measured areal radius $ar$, $N(r)=\sqrt{1-r^2}$ and spatial line element $a^2(dr^2/f+r^2d\Omega^2)$ with $f=N^2-2\epsilon m(r)/r$ to first order. This defines $m$ through radial lengths. The scalar curvature obeys $a^2\,{}^{(3)}S=2(1-f-rf')/r^2$. Hence
$$
 \delta G_{nn}=\tfrac12\delta{}^{(3)}S=2m'(r)/(a^2r^2)
$$
by the Gauss identity, since extrinsic curvature vanishes at reference. No lapse perturbation or pressure enters.

At fixed boundary $R$, $\delta V=4\pi a^3\int_0^R r m/N^3\,dr$. Compensate by moving the boundary to restore volume. Using $dA/dV=2N(R)/(aR)$ gives
$$
 C=-\delta A|_V/(8\pi a^2)=\frac{N(R)}R\int_0^R\frac{r m}{N^3}\,dr
 =\int_{[0,R]}g_R(r)\,dm(r),\qquad
 g_R(r)=\frac{1-N(R)/N(r)}R.
$$
This derives the [source kernel](../skystress/README.md#the-radial-test-without-an-entropy-fit) independently on the geometry side.

Suppose $m$ is constant between shells, zero below the first, with just two signed jumps $m_i$ at known $r_1<r_2<R$. Then $C=g_1m_1+g_2m_2$. One slope leaves the direction $(g_2,-g_1)$ invisible. A single independent proper length change between **fixed areal stations** $r_2<s<t\le R$ supplies the missing number,
$$
 J(x)=1/N(x)-\operatorname{atanh}N(x),\quad
 M=\frac{\delta\ell(s,t)}{a[J(t)-J(s)]}=m_1+m_2,\quad
 m_1=\frac{C-g_2M}{g_1-g_2},\quad m_2=M-m_1 .
$$
Indeed $J'=1/(rN^3)$. A station interval inside the gap reads $m_1$ by the same rule. Thus **two station intervals predict a withheld area slope**. For a transfer with measured $M=0$ between the two positive radii in the table,
$$
 -\delta A|_V/(8\pi a\,\delta\ell(r_1,r_2))=0.3862752355 .
$$
The error in $m_1$ is bounded by $(e_C+g_2 e_M)/(g_1-g_2)$ at exact radii. Near-coincident shells are poorly conditioned. A central atom is a shrinking-core limit with finite $g_R(0)$. A smooth centre has $m=O(r^3)$, and $J(0)$ diverges. Use stations bounded away from zero.

**A held source test.** Let $dE$ be independently calibrated incremental Killing energy, $dE=4\pi a^3r^2\delta T_{nn}\,dr$ on the reference. The normal Einstein prediction is precisely $dm=G_N\,dE/a$. At equal incremental Killing energy the two positive radii predict an area contraction ratio **2.529044**, the antipodal controls **1**. Equal actions require a common conversion to this energy. Equal *local* energies instead carry factors $N(r_i)$. The measured angular labels still need physical shell support and spherical averaging.

For two linearly independent source changes in these shells, apply the inversion to each. The recovered two-column response must equal $G_N/a$ times the source matrix. Pure transfers at fixed total span only one direction. Without a curvature support restriction the two scalar readings cannot localize an arbitrary profile. A third interior jump permits nonzero signed changes with both moments zero.

The missing independent observation is a fixed-volume area change on that same redistribution and a radial station comparison, or two such station intervals with area held out. Static radar can supply proper length by integrating local lapse times optical time along the path if the lapse and stationarity are separately established. A shutter phase or an entropy slope chosen using $g_R$ supplies neither geometric datum.

## Two readings imply the normal equation on two shells

Take two distinct apertures $R,S$ both enclosing both cells. Let the two retained entropy slopes be $S'_R,S'_S$ from [the same measured transfer](REDISTRIBUTION.md), with coefficients recalibrated at each aperture. Write $p_i=\lambda_i\,\partial_t p_i^{\rm active}$ for the signed, frequency-weighted changes. Use $L^2=2a^2$ and $\eta\,4\pi L^2=\ln2$ as in the [uniform test](../scopes/README.md). At each aperture the **physical** fixed-volume stationarity premise would give
$$
 g_R(r_1)m_1+g_R(r_2)m_2
 =-\frac{\partial_t A_R|_V}{8\pi a^2}
 =\frac{S'_R}{\ln2}
 =g_R(r_1)p_1+g_R(r_2)p_2.
$$
The determinant of the two rows is
$$
 \frac{[N(R)-N(S)] [N(r_2)^{-1}-N(r_1)^{-1}]}{RS}\ne0 .
$$
Consequently $m_i=p_i$ separately. The same inversion works with one area comparison and one exterior length comparison establishing $M=p_1+p_2$. In particular a pure transfer needs an independent exterior null in this version. A zero total source alone cannot supply the null.

[Split.lean](Split.lean) checks the determinant (`independent`), the inversion (`recover`), and the final conversion (`normal`). With the independent physical duration $\Delta=2\pi a(2k/\ln2)$, $G_N\ln2=2\pi a^2$ and a measured Killing energy slope $E_i$ satisfying $E_i\Delta=2k p_i$, this gives
$$
 a m_i=G_N E_i .
$$
Combined with the spatial curvature identity above this is the integrated normal Einstein comparison on the two shells. The geometric and support derivations are given here in prose. Lean takes the two linear geometry identities and their physical comparisons as hypotheses. No component involving a different normal follows without its own measurement or a symmetry proof.

**Numerical predictions for the controlled redistribution.** In the shrinking-core limit $r_1=0$, $r_2=1/\sqrt2$, $p_1=1/2$, $p_2=-1/2$, the following [test values](test_cuts.py) are derivatives at zero. Both area derivatives use the same fixed-volume rule, each relative to the original volume of its own aperture. The length tests hold the two stations at fixed areal radii.

| Observable | Predicted derivative per unit transfer |
|---|---:|
| $A_{3/4}/(4\pi L^2)$ | −.182651 |
| $A_{7/8}/(4\pi L^2)$ | −.114589 |
| Proper length in units $a$ between $r=.30$ and $.60$ | +.488462 |
| Proper length in units $a$ between $r=.72$ and $.74$ | 0 |

Only the entropy contrast at the first aperture has been sampled in the new receiver. The second aperture and both geometric intervals are predictions. The lengths follow from $\partial_t\ell/a=m[J(t_2)-J(t_1)]$ for a station interval $(t_1,t_2)$ on a constant part of the profile. The calculation requires the spherical average of the exchange variation, a common energy convention and no unaccounted work. The two angular programs alone do not establish those assumptions. A change in the total price, a different density outside the two shells or a different proper clock can give other readings.

From RER run
~~~sh
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/scatter/test_cuts.py
~~~
