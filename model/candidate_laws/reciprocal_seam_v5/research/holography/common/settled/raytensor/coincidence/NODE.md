# A zero of the source on one tilted cut

At one shared Y aperture H predicts a zero excess on X− and a positive excess on X+. A,C can recover the missing normal derivative there from two spatial surveys. Under the [common conformal chart](OVERLAP.md), the X− curvature excess has a strictly negative **signed** part at every sufficiently small positive drive. A finite change in the price of an excess cannot turn zero into this reading, even with a separate price for each direction and drive.

[Registration](README.md#2a--who-compares-what) · [Two references](CENTRE.md) · [Overlap proof](OVERLAP.md) · [Independent numerical check](test_node.py)

## 2a · The two records

Use Level 202 job 20261216-v5-r13952-02, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The opening comes from the archive. This is a new follow-up setting in the [uniform receiver range](../UNIFORM.md), evaluated from the registered probabilities. There are no new empirical counts.

H (1600534556) uses the original equilibrium score reference. A,C (1600534730, 1600534731) use independent scores admitted at the setting and at zero. Take $u=(3/5,4/5,0)$, $d=7/128$, $E=d^2/36$ and its reversal. Place both receivers at the spatial setting $y=(0,r,0)$ with $r=1/\sqrt6$, $s=\sqrt{1-r^2}$. Use the X filters $n_\pm=(5/4,\pm3/4,0,0)$. Subscripts $\pm$ denote tilts. The sign of the drive is written separately.

The spatial lifts of the sharp polarization are $b_-=(0,4/5,0)$ and $b_+=(3/2,4/5,0)$. Thus at the same aperture $B=b_\pm\cdot y$, $B^2=8/75$. The original H activation excess per accepted comparison is
$$
p_\pm(E)-1/2=\frac{E}{168}(|b_\pm|^2-6B^2).
$$
The factors in parentheses are **zero** and **$9/4$** respectively. The X+ excess is $1.11262\,10^{-6}$ at positive drive. The A,C controller instead has excess $-EB^2/28$ on both tilts. The check evaluates [the two actual admission laws](reader.py) and the shuffled control, which erases the centred contrast. The zero at X− follows algebraically from the [pilot moments](../centred/README.md), independently of numerical rounding. It concerns the mean signed extra action. The controller, pilot losses and the background active reports still exist.

## 2b · Recover the normal from the surveys

Keep the matched events, normals and conformal ruler $g'=U^{-2}g$ of [OVERLAP](OVERLAP.md), with $U=(2Q)^{-1/2}$ from angular openings or $U=s/(2\nu)$ from the mark clock. Use the projected coordinates of the [unit chart](../centred/README.md). Take the increasing local X tangents at the shared event. In ambient time and X coordinates they are $e_\pm=(\pm3/4,5/4)$ with zero remaining entries. In particular $ds(e_\pm)=0$. Their signs give
$$
 n_-=(8e_+-17e_-)/15,\qquad
 n_-U=(8\partial_{X+}U-17\partial_{X-}U)/15 .
$$
The first identity returns $(5/4,-3/4)$ exactly. It uses the tangent identifications alone. It does not assign a signal speed or impose a field equation.

There is a direct cross-check using the common **Y derivative**. Here $dB(e_+)=3/2$, $dB(e_-)=0$, $dB(n_-)=4/5$ and $ds(n_-)=0$. Along either increasing Y coordinate, $dB/dY=4/5$ and $ds/dY=-r/s$. For the measured mark rule $1-2Q$ is proportional to $s$ at fixed $B$, so $U_s=(U^3-U)/(2s)$. Consequently
$$
 n_-U=\partial_Y U+\frac{r(U^3-U)}{2s^2}.
$$
The raw radial slope alone misses the second term. At positive common drive the two derivatives $\partial_YU$ and $n_-U$ are respectively $5.40618\,10^{-7}$ and $6.00687\,10^{-7}$.

The background cuts are totally geodesic. Rescaling the metric gives second fundamental form $\pm(n_-U)$ times the induced metric, with the overall sign depending on convention. For the unit normal $N_-=Un_-$ the Gauss identity therefore gives
$$
 J_-(E)=(G(g')+3g')(N_-,N_-)
 =\tfrac12 R^{(3)}_- -3+3(n_-U)^2 .
$$
The correction has a **plus** sign. Compute the intrinsic term solely on X− using the round spatial metric $\gamma$,
$$
 \tfrac12 R^{(3)}_--3=3(U^2-1)+2U\Delta_\gamma U-3|\nabla_\gamma U|^2,\qquad
 \Delta_\gamma U=U_{XX}+s^2 U_{YY}+U_{ZZ}-3r U_Y .
$$
The gradient square is $U_X^2+s^2 U_Y^2+U_Z^2$. Thus small matched changes of the local X settings and a spatial survey on X− suffice under the stated smooth calibration. Equivalently $\Delta_\gamma U=LU+p(n_-)^2U_{BB}$ with $L$ the **common part** in the overlap proof.

## Exact signed control

On X− the normal coefficient $p(n_-)^2=6B^2$, so $J_-(E)=I+6B^2C=\mathcal D$ directly. To avoid conflict with the receiver position write
$$
 x=EB^2/14,\quad v=x^2,\quad t=\frac{zs x}{1+v},\qquad z=\frac4{3\pi},\qquad F=2Q=1-t .
$$
Put $a=B t_B/t=2(1-v)/(1+v)$, $A=40v(3-v)/(1+v)^2$ and $K=3/(4s^2)-3(1+a)^2/4+9a^2$. Substituting $U=F^{-1/2}$ into [the two contractions](OVERLAP.md) gives
$$
 \mathcal D F^3=3tF^2+F(Lt+6B^2t_{BB})
       +\tfrac34|\nabla t|_g^2+9B^2t_B^2.
$$
Indeed $Lt+6B^2t_{BB}=-(3+A)t$ and $|\nabla t|_g^2=t^2[s^{-2}-(1+a)^2]$. This yields
$$
 J_-(E)=-At/(1-t)^2+t^2[K-3(1-t)]/(1-t)^3 ,
$$
$$
 \frac{J_-(E)-J_-(-E)}2
 =\frac{t}{(1-t^2)^3}
 \left[-A(1-t^4)+t^2\{K(3+t^2)-6(1-t^2)\}\right].
$$
For $E>0$, $0<v<.001$ and $0<z<1/2$ one has $A>119v$, $t^2<s^2 v/4$ and $K\le 3/(4s^2)+36$. The bracket is less than $-91v$. This sign includes both the common attenuated setting and the unit-gain scale check. The algebra applies to the registered drive range. The unit-gain comparison is only a scale check.

The [test](test_node.py) independently differentiates the two spatial confirmation probabilities at 55 decimal digits. At common gain and positive drive the intrinsic contribution is $5.50246\,10^{-13}$ and the extrinsic term is $1.08248\,10^{-12}$. Their sum is $1.63272\,10^{-12}$. The signed half-difference is $-1.05443\,10^{-17}$. Both vanish with the drive. Dropping the extrinsic term fails the comparison.

These values are below the [counting precision](CENTRE.md). Even the source null requires calibration. At the node the derivative of the original priced excess in Y is $-24(zEs/14)(4/5)^2r$. A displacement of about $7.3\,10^{-13}$ would produce a source term as large as the signed residual at common gain. This is a sensitivity estimate for the source alone. A physical comparison must propagate uncertainty in both surveys and their matching. The conclusion excludes multiplying the same excess by any finite price on this conformal identification. It permits an additive contribution, a different source, an altered ruler or different matching. The physical interpretation of the metric and clocks remains open.

From the repository root run

    m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.coincidence
    .venv/bin/python -B -Werror -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_node"
