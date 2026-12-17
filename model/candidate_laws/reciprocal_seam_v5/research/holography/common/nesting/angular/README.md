# How many clocks measure a rim?

[Replay](survey.py) · [Results and input hashes](result.json) · [Independent checks](test_survey.py) · [Two occupied rims](../../lapse/rim/README.md) · [Original signs](../../../band/README.md)

**2b · A conditional survey at 1113.** Six transverse area readings would determine the leading proper ball deficit on the [19-home fit](../../join/proof.json). Alternatively, nine proper echo durations would determine the entire area versus volume curve for a static quadratic conformal factor, leaving both occupied rims, 790 and 1118, for checks. Both counts are sharp among those homes for the specified readings. This uses extra apparatus. The archived return dates count visits. They do not supply those durations or transverse areas.

**2a · An available angular comparison.** The twelve directions calibrated from booked signs integrate all spherical polynomials of degree at most five. Two archived Level 10 cohorts pass a quartic check. These are directions of colour response. Identifying their Gram matrix with spatial bearings at 1113 requires another comparison. In particular, the [two-triad clock test](../../../diamonds/bearings/README.md) constrains such identifications. The Level 10 and 202 readings are separate.

## If observers have a common sphere

Take the angular mean with total weight one. In static optics
$ds^2=\Omega(x)^2(-dt^2+|dx|^2)$, use an instantaneous reflector at the centre and each stationary rim observer's **own proper time** between emission and return. At optical radius $R$, this gives $T(n)=2R\Omega(Rn)$ and $A=\pi\langle T^2\rangle$. Thus apply a quadrature to **squared** times. A separate volume comparison is necessary when matching balls by volume.

For the calibrated carrier the six antipodal pairs have unit axes $n_i$ with $(n_i\cdot n_j)^2=1/5$ for distinct axes. Put $P_i=n_i n_i^T$. Their Gram matrix is $(4I+{\bf1}{\bf1}^T)/5$ in the trace inner product. Hence they span the symmetric matrices, $\sum P_i=2I$, and from $f_i=n_i^THn_i$ one recovers
$$
H=\tfrac54\sum f_iP_i-\tfrac14\sum f_i\,I .
$$
Applying this identity to a second matrix $K$ gives
$$
\tfrac16\sum f_i(n_i^T K n_i)
=\frac{\operatorname{tr}H\operatorname{tr}K+2\operatorname{tr}(HK)}{15}.
$$
The right side is the spherical mean by rotation invariance and $\langle n_1^4\rangle=1/5$ for one Cartesian component. These products span homogeneous quartics. Antipodal averaging kills the odd terms through degree five. This determines the integral, even when the full function remains ambiguous. For a signal through degree three the rule also gives its exact second angular moments.

**Minimality, exact scalar samples.** For even quadratics one can use three orthogonal rays and fewer fail by squaring an unseen linear form. For degree four, fewer than six samples miss a nonzero homogeneous quadratic, whose square has positive integral. For degree five any exact rule with nonzero signed weights needs at least twelve samples. Let $Y$ be the evaluation matrix of the six homogeneous quadratics, necessarily rank six. Choose a linear form $l$ nonzero at every sampled point. By oddness,
$Y^T\operatorname{diag}(w_i l(n_i))Y=0$.
The invertible diagonal matrix carries the six dimensional column space into its orthogonal complement. Hence $N-6\ge6$. The same argument with linear forms in $Y$ gives six for degree three. Arbitrary exact decoders on this polynomial class also induce linear rules since the integral must vanish on the evaluation kernel. The argument applies to positive signals by small perturbations of a positive constant.

**Limit and error.** At degree six $g=(1-t^2)(t^2-1/5)^2$, with $t=n\cdot n_1$ relative to any one axis, vanishes at all twelve points and has mean $16/525$. A small multiple added to a constant squared time is invisible. If the signal lies within $\epsilon$ uniformly of degree five, the rule's bias is at most $2\epsilon$. Add $L\delta$ for directional error $\delta$ in an $L$-Lipschitz signal, and $(2M+e)e$ for time error $e$ with $|T|\le M$. Multiply the sum by $\pi$ to bound area error.

## The actual angular check

On [eligible Level 10 grants](../../../band/acquire.py), take the **calibrated mean** corrected signed differences on blades 13, 7, 5, reversing the second, divided by $G=(3+\sqrt3)/25$. This gives the twelve vectors $(a,b,c)$ per route class. The distinct corrected blades 0, 1, 4, 6, 12 predict signed differences $Gf$ with
$$
 f=((b^2-a^2)/2,(c^2-b^2)/2,-ab,-ac,-bc).
$$
Each component's square has spherical mean $1/15$. With empirical plus-minus differences $D$ in these other settings, form $\sum_{i,j} f_{ij}D_{ij}/(60G)$. The [archived counts](../../../band/counts.json) give the following results. These settings were available in the archive before this analysis.

| Word | Signs | Quartic score | Simultaneous half-width |
|---|---:|---:|---:|
| 30 | 57,905 | 0.0505233 | 0.019613 |
| 31 | 18,852 | 0.0692863 | 0.034445 |

Both intervals include $1/15$ and exclude zero response or sign reversal. For independent Bernoulli readings conditional on settings, counts $N_{ij\pm}$ and common bin means, Hoeffding gives half-width $\sqrt{(\log400)\sum_{ij\pm} (f_{ij}/(60G))^2/N_{ij\pm}/2}$, family risk at most 1% across the two words. The sampling assumption is additional to reproducible pseudorandom replay. This tests one contraction. The exact quadrature uses the calibration, not an exact Gram measurement from finite frequencies.

## Using the actual unequal radii instead

In the [joint placement](../../join/placement.py) take centre 1113 and 18 noncentral vectors $x_i=r_i n_i$, addresses relative to 1597150000. Each occupied sphere at $r=0.4979857047$ or $0.9999391484$ has only one named home. Two different survey hypotheses permit combining unequal radii.

1. **Transverse areas.** Supply Riemann normal coordinates and a calibrated infinitesimal transverse area per central solid angle $j(r,n)$. Assume the small-ball bound
$$
\left|(1-j/r^2)/r^2-n^THn\right|\le Cr,\qquad H=\operatorname{Ric}^{(3)}/6 .
$$
Use 1118, 796, 1119, 1107, 1105, 1104. With the [signed weights](result.json) satisfying $\sum w_i P_i=I/3$, the weighted normalized readings recover $q=\operatorname{tr}H/3$ within $E=\sum |w_i|(Cr_i+\delta_i)$ for normalized detector errors $\delta_i$. At proper radius $R$, $A/(4\pi R^2)=1-\hat qR^2$ within $R^2(E+CR)$ and $V/(4\pi)=R^3/3-\hat q R^5/5$ within $ER^5/5+CR^6/6$. These inequalities bracket admissible radii at specified volume. At $V=4\pi s^3/3$ the leading fractional deficit is $3qs^2/5=\mathrm{Scal}^{(3)}s^2/30$.

2. **Static optics.** Supply optical coordinates and a central rate normalized to one. Assume $\Omega(x)=1+b\cdot x+x^THx$ positive on the survey, with bounded deviations treated below. Ask 1119, 1115, 785, 787, 1112, 1105, 1104, 1117, 1114 for centre reflections. Each $T_i/(2r_i)-1$ gives one equation for the nine coefficients. The exact inverse predicts **every** other local timing, including 790 and 1118. The maximum amplification of equal absolute normalized errors over the five reserved readings is 8.503 or less. These predictions remain prospective.

**Exact test on the placement.** For transverse observations use the six quadratic monomials on $n_i$. For optics use the three linear and six quadratic monomials on $x_i$. Let $c$ denote the row extracting the average of the three diagonal coefficients. For each of 8,568 five-home and 43,758 eight-home subsets respectively, appending $c$ gives a nonzero integer determinant after clearing denominators. Thus fewer readings miss a perturbation with nonzero trace. In optics this perturbation about flat space changes the leading fixed-volume deficit, even with a free gradient. Each listed square matrix $M$ is invertible. For the 14 local candidates within radius five, $w=cM^{-1}$ has minimum worst-case noise gain 2.871069 or 1.276709 respectively, rounded upward. Indeed $y=M^{-1}\operatorname{sgn}(w)$ satisfies $|M_i y|\le1$ at **all** local rows, and $cy=\sum |w_i|$. Opposite small multiples of $y$ can be hidden by corresponding bounded errors. The nearest six and nine give 35.664 and 13.627. This optimizes equal absolute normalized errors on this chart. A shorter validity radius or unequal errors change the choice.

## Fixed proper volume from the static survey

These are optical spheres. Geodesic balls in a general conformal metric can have different boundaries. Write $u=b\cdot n$, $v=n^THn$, $B=\langle u^2\rangle$, $q=\langle v\rangle$. Then
$$
\begin{aligned}
 A(R)/(4\pi R^2)&=1+(B+2q)R^2+\langle v^2\rangle R^4,\\
 V(R)/(4\pi)&=R^3/3+3(B+q)R^5/5+
 3\langle v^2+u^2v\rangle R^7/7+\langle v^3\rangle R^9/9.
\end{aligned}
$$
This follows by integrating $\Omega^2$ on the sphere and $\Omega^3$ in the interior. Compute the sixth moment from the recovered polynomial, using $\langle n^{2a}\rangle=\prod_j (2a_j-1)!!/(2|a|+1)!!$. Direct twelve-point averaging can miss it. Positive lapse makes volume strictly increasing. At $V=4\pi s^3/3$, the leading correction to $A/(4\pi s^2)$ is $(4q-B)s^2/5$.

For polynomial miss at most $\epsilon$ on both the calibrated sites and the target ball, normalized timing errors at most $e$, and monomial row $m(x)$, the fitted lapse error is bounded by
$\epsilon+(\epsilon+e)\|m(x)M^{-1}\|_1$.
Use a uniform bound on the target ball and add or subtract it in the constant term. When both polynomials stay positive, their volumes bracket the target radius. Bound each area term over that interval. For an **artificial instrument check only** on the fitted 1113 sites, $\epsilon=e=10^{-7}$, the [specified anisotropic signals](result.json) and $V=4\pi/3$ give $A/(4\pi)$ between 0.9983404495 and 0.9984412719 by exact rational bisection and outward rounding.

For a gravity comparison repeat the survey in both arms of the [same transfer](../../loggate/README.md) at common proper volume. The records must justify the coordinate and timing conversion, the angular or radial error bound and the match of these regions to the entropy experiment. The fitted data alone still allow the [unseen smooth changes](../../lapse/rim/README.md#why-even-a-clock-on-each-rim-can-miss-the-change).

## Replay from the repository root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.angular
.venv/bin/python -B -m "$p.survey"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/angular
~~~
