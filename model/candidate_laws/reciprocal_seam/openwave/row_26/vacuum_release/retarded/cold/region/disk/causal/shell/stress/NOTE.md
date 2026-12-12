# How much momentum reaches the rim?

**On the free chart the phase generator's long reach does not force significant stress at the outer cut.** At radius 16 the absolute first moment of outgoing traction is less than $7.4\times10^{-9}$ of phase work throughout the family of currents below. One member gives exact zero on every crossing seam. An independent derivative of the phase generator gives a bound of $2.8\times10^{-8}$ on the corresponding virtual area force. Both bounds hold for every launch and age in the [two-disk experiment](../NOTE.md). They concern the field excess on the triangular chart. Identifying either reading with a normal component of three-dimensional Einstein curvature is a separate physical premise.

[Replay](rim.py) · [Measurements and rational limits](readings.json) · [Controls](test_rim.py) · [Scalar identities](Rim.lean)

## What neighbours compare

Take arbitrary real initial streams $q_0,u$ on the 61 faces within radius four. In the disk's normalized units take $B_0=Hu$, $z_0=q_0+B_0/6$. Here $H=C^\top C$ is the triangular Laplacian, $C$ takes one difference per undirected edge and $B$ is the magnetic flux. After zero, one or two paired counts, $z,B$ are supported within radius seven. The free update is
$$
 B'=B-Hz/3,\qquad z'=z+B'/3.
$$
On the period 192 or 384 chart let A prepare the pulse, and let the two owners beside each cut seam compare their local records. Use the same c3 pairing at each c6 count, the c5 blank and hidden opposite signs. This is a prepared free experiment. No archived data enter. On matched copies the owners compare electric differences and fluxes. Subtract the blank second moments. Per unit occupied probability these differences give products of the displacements because the c5 fluctuations are unchanged on each arm. For noncommuting pairs use the symmetric product from squared sums on separate copies. This needs the calibrated quadratures. Multiplying the two pooled means would give zero.

Use six unit directions $a$, $j=i+a$, $e_{ia}=z_j-z_i$, $D_i=\sum_a a e_{ia}/3$ and $L=Hz$. In one comparison the [local work and current](../../../held/stress/NOTE.md), with the raw fields divided by $\sqrt{18}$, give
$$
 w_i=(B_i B'_i+\tfrac12\sum_a e_{ia}^2)/6,\quad
 J_{ij}=-(B'_i+B'_j)(e_{ia}+e'_{ia})/36,\quad
 w'_i-w_i=-\sum_jJ_{ij}.
$$
Place half the momentum of each seam at each end. With $c^2=1/6$, the momentum of a face at the intervening half count is $p_i^+=3\sum_a aJ_{ij}$. Denote the preceding value by $p_i^-$. It uses $z^-=z-B/3$ and $B$. At launch this is an algebraic continuation, with no claim of a record before launch.

**Outgoing traction.** A vector on each oriented seam with $T_{ji}=-T_{ij}$ satisfies
$$
 p_i^+-p_i^-=-\sum_{j\sim i}T_{ij},
$$
$$
 T_{ij}=\frac13\left[
 \frac{e_{ia}(D_i+D_j)}2+
 a\left(
 \frac{B_i^2+B_j^2+B_i'^2+B_j'^2}{12}
 -\frac{\sum_d e_{id}e_{jd}+e_{ia}(L_j-L_i)}6
 \right)\right].
$$
To derive this, first put $-B'_i(D_i+D'_i)/2$ at the face. Its change is $L_iD_i/3-(B'_i(DB')_i+B_i(DB)_i)/6$, writing $D$ also for the gradient operator. Since $D_j-D_i=\sum_d d(e_{jd}-e_{id})/3$, or equivalently $D_j-D_i=\sum_d d(e_{i+d,a}-e_{ia})/3$, one has
$$
 L_iD_i=-\sum_a e_{ia}(D_i+D_j)/2+\sum_a a\sum_d e_{id}e_{jd}/6 .
$$
For the half share subtract $\sum_a a(B'_j-B'_i)(e_{ia}+e'_{ia})/12$ from the temporary face momentum. The change of this subtraction gives the displayed traction. [Lean](Rim.lean) checks the per-component change and the redistribution. On one face the [tests](test_rim.py) check all 741 quadratic coefficients of the balance in integer axial components. They use unit inputs and pair sums for both fields at all 19 stencil sites. A separate test sums the measured currents directly on a moving list of owners, subtracting the momentum of newly admitted owners.

## The phase clock fixes a total, with several local assignments

Let $x=\lambda/36$ for eigenvalue $\lambda$ of $H$, $\theta=2\arcsin\sqrt x$, and $f(x)=\theta/\sin\theta$, continued at zero. For each $0\le\alpha\le1$, apply $f(H/36)^\alpha$ to one field in each product and $f(H/36)^{1-\alpha}$ to the other, symmetrizing the two. These filters commute with the free step and translations. Polarization proves both balance laws unchanged in form. Summing the resulting $w_i$ gives exactly the [positive phase work](../../../SUPPORT.md) $W$ by Parseval. At $\alpha=1/2$ the densities are nonnegative. At $\alpha=0$ only one factor requires filtering. A filter can be applied to recorded covariances at analysis time. It is generally nonlocal.

For a travelling mode of velocity $v=\nabla\lambda/(18\sin\theta)$ the total momentum is $Wv/c^2$, and the summed tensor $\sum_{i,a}a\otimes T_{i,i+a}/2$ is $Wv\otimes v/c^2$. Indeed the scalar in parentheses in the traction averages to zero since $\langle B^2\rangle=\lambda\langle z^2\rangle$ and $\sum_d\langle e_{id}e_{jd}\rangle=2\lambda\langle z^2\rangle\cos(k\cdot a)$. The remaining tensor is $f\langle z^2\rangle\nabla\lambda\otimes\nabla\lambda/18$ per face. The tests check three wave directions. Thus group transport fixes the total momentum in the class of translation-invariant conserved quadratic forms with this modal calibration. Translation invariance pairs opposite wavevectors, and time invariance leaves the travelling intensities since $0<\theta\le\pi/3$ on the nonconstant modes. No moving list has been interpreted as a Lorentz boost.

## Bounds without sampling the space of launches

Use integer chart cut $R\ge9$ well short of wrap. Each crossing seam has both endpoints at distance greater than $R-1$. Every raw factor $e,D,L,B,B'$ in the traction vanishes beyond radius eight. At $\alpha=0$ **each crossing traction is zero**, whatever the filtered factor. The work density vanishes outside radius eight. These support statements persist under finite-stencil changes with the same unfiltered support and blank subtraction. They concern ensemble excesses.

For all splits, put $d=R-8$ and
$$
 t_d=\frac{2(d!)^2}{3(2d+1)!}.
$$
On either period 192 or 384 the filter at a crossing endpoint can be replaced by its series starting at degree $d$. Lower powers cannot reach that endpoint. To bound the remainder, write
$$
 f(x)=\int_0^1\frac{ds}{1-(1-s^2)x}
 =\sum_{m\ge0}a_m x^m,\qquad a_m=\frac{4^m(m!)^2}{(2m+1)!}.
$$
The sequence is decreasing and its ratios increase. Thus $g=1-1/f$ has nonnegative coefficients. Indeed $g_1=a_1$ and $g_n=a_n-\sum_{j=1}^{n-1}g_j a_{n-j}$, with the subtracted sum at most $(a_n/a_{n-1})a_{n-1}$ by induction. In $(1-g)^{-\alpha}$ the coefficient of $g^m$ for $m\ge1$ is at most $\alpha$. Hence the degree-$d$ tail has operator norm at most $2\alpha t_d$ on $0\le x\le1/4$. The two tail norms multiply to at most $t_d^2$.

For the raw solution set $Q_i=B_i^2+B_i'^2+\tfrac12\sum_a e_{ia}^2$. Then $\sum Q_i\le12\sum w_i\le12W$ by $\|Hz\|^2\le9\|Cz\|^2$. Cauchy–Schwarz on the four terms of $3T_{ij}$ gives respective bounds $1/\sqrt3,1/12,1/6,\sqrt{24}/6$ times $Q_i+Q_j$. Their sum is below two. For a polarized product replace the latter sum by the geometric mean for the two solutions, by rescaling the two arguments inversely and polarizing the quadratic inequality. Each face touches at most six crossing seams. Thus for the midpoint $x_{ij}$,
$$
 \left|\sum_{\rm out}x_{ij}\cdot T_{ij}\right|
 \le(R+1/2)\sum_{\rm out}|T_{ij}|
 \le48(R+1/2)t_d^2 W .
$$
Outside the disk the absolute work sum is bounded by $t_{d+1}^2 W$ by the same argument, using $6w_i=2B_i^2/3+\tfrac12\sum_a(e_{ia}+B_i/3)^2$. At radius 8 itself the latter bound is $W/81$. This is a support allowance for split work, separate from the two-disk entropy error.

## An independent check directly from phase work

Does varying the actual generator, instead of assigning its density, give a large exterior response? Take a **virtual** perturbation of the area matrix $A$ from unit area in the [area-weighted c2 step](../../../../../../../../../../SPEC.md). Keep the integrated flux $B$ and stream $z$ fixed, and consequently use $A^{-1}B$ in the second shear. As a separate mathematical probe allow electric stiffness $H=C^\top \operatorname{diag}(k) C$ near the unit weights. The native chart specifies the areas and weights. An actual deformation or continuous adjustment is not one of the measured operations here.

Introduce $u=1-s^2$ and $M=(A-uH/36)^{-1}$. In canonical coordinates $A^{1/2}z,A^{-1/2}B$ the clock uses stiffness $A^{-1/2}HA^{-1/2}$. The preceding integral formula for $f$ gives
$$
 6W(A,k)=z^\top Hz+\int_0^1
 \left[\tfrac u{36}(Hz)^\top M Hz+B^\top M B-\tfrac13 B^\top M Hz\right]ds.
$$
Differentiating the inverse and then setting $A=k=1$, write $p=MB,\ Y=M Hz,\ E=C M z,\ D=C M B$. The area and stiffness responses are fixed by this choice of continuation,
$$
 -6\partial_{A_i} W=\int_0^1[(p_i-Y_i/6)^2-s^2(Y_i/6)^2]\,ds,\qquad
 6\partial_{k_e} W=\int_0^1[(E_e-D_e/6)^2-s^2(D_e/6)^2]\,ds .
$$
The replay uses 16 quadrature nodes. An independent dense eigensolve perturbs both weights and checks the directional derivative.

The analytic bound needs no quadrature. Each factor before applying $M$ is supported through radius eight. The summed squared norms of the two inputs for each formula are at most $6W$,
$$
 \|B-Hz/6\|^2+\|Hz/6\|^2\le6W,\qquad
 \|C(z-B/6)\|^2+\|CB/6\|^2\le6W
$$
by $H\le9I$. In each seam orientation the filter commutes with differences. The resolvent tail has norm at most $g_d=4/(3\cdot4^d)$. Thus the sum of absolute area derivatives over $|x_i|>R-1$ is at most $g_d^2 W$, and the same bound holds for the stiffness derivatives with each seam counted once by its chosen start. An outward virtual shift of a common edge changes the two relative face areas by $\pm2/3$ per pitch on this chart. The first moment of these area forces on the cut is bounded by $4(R+1/2)g_d^2 W$ since each face contributes at most six times. This checks sensitivity to the stated continuation, separately from momentum transport. It does not establish that a physical strain changes only these coefficients.

## Resolution and the remaining identification

All columns below are upper bounds as fractions of $W$. They use the integer cuts, without identifying the jagged chart boundary with a proper sphere.

| Cut | Absolute crossing moment | Virtual area force moment | Absolute exterior work |
|---:|---:|---:|---:|
| 10 | 0.249 | 0.292 | 0.0000227 |
| 11 | 0.0126 | 0.0200 | 0.00000112 |
| 12 | 0.000672 | 0.00136 | 0.000000058 |
| 16 | $7.4\,10^{-9}$ | $2.8\,10^{-8}$ | $5.3\,10^{-13}$ |

At cut 16 each moment allowance is much smaller than the observed 3.425% energy allowance. The lower energy estimate $0.965755W$ already allows this discrepancy. Either moment would leave a positive margin **if** the same calibrated units and transfer to the shell applied. These are two alternative tests, with no conversion to a proper normal stress supplied.

The replay uses $q_0(4,0)=1$, $q_0(1,-2)=-2$, $u(4,0)=2$ and $u(-2,4)=1$, zero elsewhere. This asymmetric example at age two returns $4.53\,10^{-7}W$ signed crossing moment at radius eight with the one-sided filter. Radius nine is the first of the tested enclosing cuts with exact support protection for this assignment. Moving a balanced pair of fluxes onto the outer cut and the origin, with zero initial electric displacement, gives a positive $0.062899$ on its eastern seam. In detail, take $z=0$, $B(16,0)=1$ and $B(0,0)=-1$ with the one-sided filter. The eastern component on that seam is $[f(H/36)B]_{(16,0)}/18$ from the magnetic term alone. These are ideal quadratic readings. Tiny positive numbers near machine roundoff in the filtered replay carry no precision claim.

**Why the pressure definition matters.** A six-spoke wheel centred at $(16,0)$ adds unit tension along every spoke and the opposite tension along the six perimeter edges. Its forces sum to zero at every face. Its total stress tensor is also zero. Yet the signed midpoint moment across the cut changes by $3/2$. The tests check this explicitly. Weighting that wheel by the distant total work would preserve every momentum balance while modifying the normal reading. Such a prescription would need the exterior owners to receive the interior work and to choose a wheel. It is excluded by a blank-subtracted local response in a silent collar, or by the specified phase-work derivative. Conservation alone cannot exclude it.

The positive result is a controlled exterior stress for the **same freely advancing field** on the screen, allowing its nonlocal phase price. An implication to release still needs the independently matched proper survey, the relation between the field and total gravitating energy, and a proof that the corresponding geometric normal stress uses this local reading or a bounded alternative. No three-dimensional boost, geodesic or emergent length is inferred from the moving list of face owners.

From RER run
~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell/stress
python3 -B -W error -m "$m.rim" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Rim.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
