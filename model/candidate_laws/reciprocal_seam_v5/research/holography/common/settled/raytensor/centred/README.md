# One common event and two independent references

For a sharp signal the eleven spatial surveys have a common smooth spacetime representative. At the central event its Einstein tensor agrees **exactly at finite drive** with the unchanged two-bank source, subject to the physical units and reference rate below. A comparison away from the centre distinguishes two candidate rulers. Even the simpler ruler fails an extension with an unchanged linear source.

[Observer protocol and registration](../coincidence/README.md) · [Centred experiment, counts and errors](../coincidence/CENTRE.md) · [Symbolic check](curvature.py) · [Controls](test_curvature.py)

## 2a · Which records change

Use v5 Level 202 fork 204, job 20261216-v5-r13952-02, shot 0. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. It identifies the opening. These are calculations on the registered follow-up probabilities, independently of the simulated frequency estimates. H (1600534556) keeps the original [D/B/blank journal](../matter/MASK.md). Only the A,C ruler (1600534730, 1600534731) changes. The new reference was selected after the [failed continuation](../coincidence/FINITE.md).

Use the [common attenuation](../matter/EQUAL.md) $d=7/128$, signed drive $E=\epsilon d^2$, $|\epsilon|\le 1/36$, sharp polarization $u=(3/5,4/5,0)$. For a filter with normal $n=(\gamma,w)$ put $M=I+ww^\top/(1+\gamma)$, $b=w+Mu$, $\lambda=|b|^2$, $B=b\cdot y$, $s=\sqrt{1-|y|^2}$. The check reconstructs the normalized signed coefficients from the filter outputs and contracts all 57 pilot weights with the [admission kernel](../UNIFORM.md). The equilibrium score divided by $d^2$ has mean $\lambda/54$. Conditioned on admission at $y$ its mean is $\lambda/56+B^2/252$. Each admission succeeds with probability $7/32$.

The controller uses the difference of independent scores with the same gain. Retain the equilibrium reference for the source. For the ruler alone take a fresh admitted reference at zero and count its retries. The two activation probabilities are
$$
p(y)=1/2+E(\lambda/6-B^2)/28,\qquad
p_c(y)=1/2+p(y)-p(0)=1/2-EB^2/28 .
$$
With $z=\sqrt2\beta$ from the [reference clock](../coincidence/PROOF.md), confirmation by two equal answers gives the opening
$$
Q=\tfrac12+\frac{zs}2\left[\frac{p_c^2}{p_c^2+(1-p_c)^2}-\tfrac12\right]
=\tfrac12-\frac{zEs B^2}{28[1+(EB^2/14)^2]} .
$$
A,C independently infer $Q$ from angular openings and from the marked clock rate $\nu=s\sqrt{Q/2}$. At the centre the latter is $1/2$ at every drive. The [sampling intervals](../coincidence/CENTRE.md) describe the precision of this comparison. The identities here apply to the generating probabilities.

The code checks 11 filters at five settings each. Shuffling admissions gives $p_c=1/2$. Independent fair polarizations before the filter leave $b=w$, hence a null at rest and a directional signal under tilt. Replacing the source by $p_c$ would erase the central action increment.

## 2b · A common reconstruction

Use a unit de Sitter chart as a calibration. Write $X=(Y,s)$ on the embedding hyperboloid with ambient signature $(-++++)$, background metric $g$, $O=(0,1)$ in this split. The linear functional $P=(1,u,0)$ is null. On a through-origin spatial cut $Y=(w\cdot y,My)$ the scalar $P(X)=B$. Thus the opening above is **one function** on the chart including the overlaps. Take either the mark metric or the extension retaining the blank information,
$$
g_m=2Q g,\qquad g_F=2Q g+2\,dQ\otimes dQ/[Q(1-Q)] .
$$
These are Lorentzian near $O$. Their restrictions give the specified spatial rulers. At $O$ their first derivatives vanish in graph coordinates. The cuts are linear in those coordinates, so their extrinsic curvatures vanish there. For every drive
$$
Q(O)=1/2,\quad dQ(O)=0,\quad \nabla^2 Q(O)=-zE P\otimes P/14
$$
with $P$ restricted to the tangent space. The nonlinear denominator enters at degree six in position. The Hessian of $\log(2Q)/2$ is the same and has zero Lorentzian trace. Hence the conformal Ricci formula gives scalar curvature 12 and
$$
G(g_m)+3g_m=\mathrm{Ric}(g_m)-3g_m=\frac{zE}{7}P\otimes P
\quad\text{at }O .
$$
The extra curvature of $g_F$ is proportional to the two-by-two minors of the Hessian. They vanish by rank one. The script computes both Riemann tensors directly from the second metric derivatives and compares every component.

A spatial tangent plane $\Pi$ gains sectional curvature $zE|\mathrm{proj}_\Pi b|^2/14$. The opposite X tilts have distinct $\lambda=289/100,16/25$ but identical transverse YZ factor $16/25$. Summing the three sectional changes gives $zE\lambda/7$. The ten measured-programme rows are invertible and predict the held eleventh factor $1681/1225$. The same tensor predicts the squared projection $(49/80)^2$ along the held spatial setting $(7,7,-7)/16$ in that cut. A common event, matched normals and vanishing extrinsic correction suffice for this [tensor inference](../coincidence/Agreement.lean). The representative proves consistency of these premises. It leaves their physical identification open.

### Unchanged source and fixed volume

The action increment per accepted report at the centre is $2k E\lambda/168$. Under the [duration and volume assignment](../SCREEN.md#the-remaining-physical-comparison), $k=\pi/4$, $\Delta=2\pi a_0(2k/\ln2)$ and $G_N\ln2=2\pi a_0^2$,
$$
8\pi G_N a_0^2\delta\rho_n=(32/\pi)E\lambda/168=z E\lambda/7
$$
at the limiting $z=4/(3\pi)$. At a measured finite rate the geometric result is multiplied relative to this by $\beta/\beta_{\rm ideal}$. The duration per accepted report, controller work, proper ruler and identification with free clocks remain physical hypotheses.

For opposite drives the [entropy half-difference](../matter/BALANCE.md) in bits is $zE\lambda R^4\sqrt{1-R^2}/210$ at ideal rate in the calibrated continuum receiver measure. At fixed volume $4\pi a_0^3\ell^3/3$ the signed area difference $(A_+-A_-)/(16\pi a_0^2)$ is $-zE\lambda\ell^4/210+O(\ell^6)$ by the small-ball formula. Thus the leading coefficients cancel for each drive. This is a paired comparison. At first order in drive even the finite-ball response is unchanged because the subtracted length variation is proportional to $s$ with $(\Delta_g+3)s=0$ on the spatial hemisphere.

### Two discriminating continuations

* On coordinate spheres of projected radius $r$, let $t$ be the direction cosine with $b$, $a=zE\lambda/14$ and $h=(E\lambda/14)^2$. Then $L^2=2Q=1-a\sqrt{1-r^2}r^2t^2/(1+h r^4t^4)$. The mark area in units $4\pi a_0^2$ is $r^2\langle L^2\rangle$, the volume in units $4\pi a_0^3$ is $\int_0^r v^2\langle L^3\rangle\,dv/\sqrt{1-v^2}$. Move both radii to match the vacuum volume at $R$. The script eliminates them in series and gives
$$
\frac{A_+-A_-}{8\pi a_0^2}
=-\frac{2a R^4\sqrt{1-R^2}}{15}
+\frac{2a(375h-131a^2)}{7875}R^8+O(R^{10}).
$$
The residual is nonzero at positive drive. This test concerns coordinate spheres with mark areas, without an assertion about all geodesic balls.
* At the event $Y=(0,0,1/2,0)$ shared by rest and the two X cuts, $s=\sqrt3/2$, $B=2/5$. On the rest time tangent $n$, $ds(n)=0$ and $dB(n)=1$. The squared clock normalization $-g_m(n,n)=2Q$ exceeds $-g_F(n,n)$ by $2Q_B^2/[Q(1-Q)]=6z^2 E^2/1225+O(E^4)$. Three distinct full spatial hyperplane restrictions determine a quadratic form since a quadratic cannot have three distinct linear factors. A clock there therefore distinguishes the full-information continuation if the tangent identifications hold. Even for $g_m$ the unit-normal contraction of $G+3g_m$ exceeds the unchanged local source $zEs(1-6B^2)/7$ by $51z^2E^2/17500+O(E^3)$, from direct conformal differentiation. This excludes extending that individual-drive identity throughout the chart. It leaves other source, time and ruler identifications to independent comparisons.

From the repository root run the following.

    m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.centred
    .venv/bin/python -B -Werror -m "$m.curvature"
    .venv/bin/python -B -Werror -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_curvature"
