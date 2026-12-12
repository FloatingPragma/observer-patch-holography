# Can two surveys force inward motion without knowing the pressure profile?

**For one weighted average, a sign suffices.** Compare freely released clock shells at radii between the two surveys. If the matched surveys measure the proper volume and area combination below, the inner ball has nonnegative rest curvature excess, and the sum of two opposite radial contractions is nonnegative through the annulus, the predicted average is inward on every tested launch at Lorentz factor four. All three geometric identifications matter. The disk computation verifies the survey **score**. It supplies no physical boost or calibrated proper area. It predicts neither an individual orbit nor a pointwise inverse-square law.

[Interval replay](pool.py) · [All bounds](readings.json) · [Tests](test_pooled.py) · [Lean implications](Pooled.lean) · [Released shell](../../NOTE.md) · [Field stress](../NOTE.md)

## What a silent collar determines

The two groups of [disk observers](../../../NOTE.md) compare a blank with the hidden mixture of opposite displacements. Before the displacements reach them, every complete measurement branch supported in the silent collar has the same probability on either arm and on the blank. At each count the displacement intertwines the free updates and commutes with that count's apparatus. Induction along the actual branch, including its adaptive choices, gives the result by [exterior](../../../../held/Capacity.lean). This requires no access to interior labels or prior correlated records that differ between preparations.

Consequently **any** improvement of a stress observable built from those records alone has zero excess. This includes functions of joint histories and the entropy of their common restricted algebra. The footprint may move provided its entire protocol remains in the collar and each comparison uses the same footprint on the blank. A nonlocal functional of interior data evaluated at the collar has no such guarantee. The [phase generator](../NOTE.md) needs a separate tail estimate.

This argument concerns local matter or information records. Applying it to *all* geometric measurements as well would give identical annular optics and clocks. The [two-cut obstruction](../../../Causal.lean) then excludes an exact stationary interpretation of the increased disk entropies under the stated local reconstruction. A viable proper survey can require more of the observers' common history than these restricted operations.

### How to transfer a zero or just a sign

Use first variations about the same flat reference in the [Einstein comparison](../../../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex). For a small ball of reference radius $\ell$ with $C=4\pi\ell^4/15$, let $s_u$ be its entropy excess, $a_u$ its proper area change at fixed proper volume, and $k_u=\delta G(u,u)$. If
$$
 |a_u+C k_u|\le e_a,\qquad s_u+\eta a_u\le e_s,
$$
then $k_u\ge s_u/(\eta C)-\epsilon_u$ with $\epsilon_u=(e_a+e_s/\eta)/C$. A saturated ceiling $S+\eta A\le C_{\rm max}(V)$ on that fixed-volume path gives the second inequality with zero error for a **right** derivative at the blank. A two-sided derivative or another argument is needed for the reverse inequality. The hidden occupancy parameter is one-sided. [Lean](Pooled.lean) checks both implications separately.

If the three small-ball entropy changes vanish by the collar result and **both** inequalities are available in absolute value, rest and opposite radial boosts of Lorentz factor two give
$$
 |P_{nn}|\le(\epsilon_++\epsilon_-+8\epsilon_0)/6
$$
via [the two-boost identity](../../Shell.lean). Thus equal errors give a factor $5/3$. This does not require choosing an improvement of field stress. It does require calibrated rest and moving proper balls.

Even outside the silent collar a weaker condition can suffice. A fixed linear Gaussian record algebra sees the same covariance translated on each arm. The arm entropies agree. Concavity gives a nonnegative entropy excess after hiding the arm. If a linear central reading is retained as a condition, the conditional covariance is also common. For each value of that reading the mixture of posterior arms again has entropy at least that of an individual conditional arm. This sign test includes linear combinations of free readings at different counts on a common algebra. It does not apply automatically to a changed detector, to a nonlinear coarse graining or to a changing vacuum subtraction. To use it on proper balls one must identify the comparison algebra and subtract the matched blank on the same footprint, including any contribution of changing the cut.

## What the clocks would compare

At a common reconstructed time let $M(R)=\int_{B_R}K$, where $K=\delta G_{00}$. Use $P_{nn}=\delta G_{ij}n_i n_j$ and $c=1$ in the geometric calculation. Label a shell by its blank radius. Its clocks begin at rest to leading order and compare the second derivative $\bar a(R)$ of their released areal radius at equal short proper times. The [dynamic identity](../../NOTE.md) gives the scaled inward reading
$$
 Y(R)=-8\pi R^2\bar a(R)=M(R)+R\oint P_{nn}\,dA .
$$
For $g=\gamma^2>1$ and $\beta=1-1/g$, the contractions along $(\gamma,\pm\sqrt{g-1}\,n)$ satisfy $k_++k_-=2gK+2(g-1)P_{nn}$. With $x=\log(R/a)$ the flux cancels, giving
$$
 Y=M-\frac1\beta\frac{dM}{dx}+Z,\qquad
 Z=\frac{R}{2(g-1)}\oint(k_++k_-)\,dA .
$$
Only $Z\ge-\delta(R)$ is needed. With the one-sided entropy argument one may take $\delta(R)=R\oint(\epsilon_++\epsilon_-)\,dA/[2(g-1)]$. Shell and integration errors require their own allowances.

### An outer average with an independent upper mass bound

Write $F_R=2\delta V_R-R\delta A_R$ at fixed labels and
$$
 Q=\frac{2(F_b-F_a)}{b^2-a^2}.
$$
For $K\ge0$ the [exact window](../../../../../../../../../../experiments/modular_monopole/Monopole.lean) gives $M(b)\ge Q$. If $M(2b)\le U$, average the identity over $b\le R\le2b$ uniformly in $\log R$. At $\gamma=2$ it gives
$$
 \langle Y\rangle\ \ge Q-\frac{4(U-Q)}{3\log2}-\langle\delta\rangle .
$$
For example, **if** the calibrated two-cut reading is at least $0.965755U$, the margin before errors exceeds $0.89988U$. The phase work of the pulse has not been established as this upper bound. This comparison uses no pressure profile.

### A stronger test using only the two enclosing surveys

Now average **inside** the annulus $a\le R\le b$. Define
$$
 L=2F_a/a^2,\quad D=\log(b/a),\quad q(x)=\frac{2a^2 e^{2x}}{b^2-a^2}.
$$
The spatial identity $F_R=\tfrac12\int_{B_R}(R^2-r^2)K$ implies $dF_R/dR=R M(R)$, hence $Q=\int_0^D q(x)M(x)\,dx$ with $\int q=1$. Only the inner ball needs $K\ge0$, to give $M(a)\ge L$. In fact $M(a)-L=\int_{B_a}(r/a)^2K$, so a lower bound on this one moment suffices. No outer mass bound, compact support, staticity or choice of material stress enters.

Before release choose the radial weights from the independent radius and boost calibrations,
$$
 J=\int_0^D q(x)e^{\beta x}dx-1
 =\frac{2[(b/a)^{2+\beta}-1]}{(2+\beta)[(b/a)^2-1]}-1>0,\qquad
 w(x)=\frac{\beta}{J}\int_x^D q(t)e^{\beta(t-x)}dt .
$$
This is a nonnegative density of unit integral in $x$. Indeed $w(D)=0$, $Jw(0)/\beta=1+J$ and $J(w+w'/\beta)=-q$. Integration by parts now eliminates **all** intermediate mass values,
$$
 J\langle Y-Z\rangle_w=(1+J)M(a)-Q,\qquad
 \boxed{\langle Y\rangle_w\ \ge L-\frac{Q-L}{J}-\langle\delta\rangle_w .}
$$
If the inner lower estimate is high by at most $e_L$ and the paired upper estimate low by at most $e_Q$, subtract another $(1+1/J)e_L+e_Q/J$. For finite subintervals the potential $JwM/\beta$ cancels at adjacent endpoints. [Lean](Pooled.lean) checks the telescoping and residual algebra. The differential identities and coverage by calibrated shells are analytic inputs. Finite samples require bounds for quadrature or measured subinterval integrals.

The sign test can fail sharply. At $M(R)=(R/a)^\beta$ with $Z=0$ it gives $Y=0$ throughout the annulus and $Q=1+J$. The inner bound $L\le1$ approaches equality for mass concentrated near the centre. The [tests](test_pooled.py) also integrate a profile with a decreasing portion and a nonzero tilted sum. Reversing the pressure sign fails that comparison.

## What the disk observations supply

Use the same 122 real input directions and all their superpositions from the [two-disk calculation](../../read.py), with the same cuts, clocks, both periods and ages zero through two. The chart speed is $c=1/\sqrt6$. Given the measured entropy slopes $\sigma_a,\sigma_b$, form
$$
 L_{\rm disk}=\frac{c\,\sigma_a}{\pi a},\quad
 Q_{\rm disk}=\frac{c(b\sigma_b-a\sigma_a)}{\pi(b^2-a^2)},\quad
 H_\gamma=L_{\rm disk}-(Q_{\rm disk}-L_{\rm disk})/J .
$$
Transferring these numbers to $L,Q$ multiplies by $2\pi/(\eta c)$ **if** $\eta F_i=i\sigma_i$ on the calibrated proper surveys. A one-sided ceiling alone does not justify this equality or the required upper bound on $Q$. The [replay](pool.py) divides the score by positive phase work only to quote a scale. The sign uses no identification with total gravitating energy.

Here are verified lower bounds on $H_\gamma/W_{\rm phase}$. The four boost settings were compared during exploration. A different boost changes both the required sign test and the radial weighting. No physical boost measurement is claimed.

| Period | Age | $\gamma=2$ | $\gamma=3$ | $\gamma=4$ | $\gamma=5$ |
|---:|---:|---:|---:|---:|---:|
| 192 | 0 | −0.134585 | 0.018979 | 0.061846 | 0.080194 |
| 192 | 1 | −0.147642 | 0.007730 | 0.051100 | 0.069664 |
| 192 | 2 | −0.194180 | −0.032350 | 0.012822 | 0.032158 |
| 384 | 0 | −0.129315 | 0.023247 | 0.065832 | 0.084061 |
| 384 | 1 | −0.141167 | 0.012971 | 0.055997 | 0.074414 |
| 384 | 2 | −0.183197 | −0.023467 | 0.021120 | 0.040205 |

Arb at 165 decimal digits verifies the matrix bounds by positive pivots in the same symmetry blocks as the parent calculation. The replay checks actual negative directions at age two for both lower boosts on both periods. A negative lower score leaves the sign undecided. At $\gamma=4$ the uniform positive margin is small. It must cover the proper-survey, boost, release and sampling errors before the implication predicts an inward average. Even a resolved average leaves the pointwise range dependence and absolute coupling to independently weighed matter to establish.

From RER with the disk dependencies run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress.pooled
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell/stress/pooled
python3 -B -W error -m "$m.pool" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Pooled.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
