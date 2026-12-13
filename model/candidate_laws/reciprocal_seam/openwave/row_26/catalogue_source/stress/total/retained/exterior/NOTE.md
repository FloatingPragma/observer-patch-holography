# Six releases and two rings of clocks

**In the static weak-field comparison, one probe can move outwards while the six-direction mean is inwards.** The measured work contrast has sixteen terms, four negative. Even with their locations unknown, a calibrated source radius would suffice to bound the angular sampling error. The mean inward acceleration at five radii is within 1% of the monopole in the control.

[Signed contributions](../readings.json) · [Bounds](readings.json) · [Exact replay](read.py) · [Adverse placements](test_exterior.py) · [Lean reductions](Exterior.lean) · [Boundary accounting](../ledger/NOTE.md) · [Light paths](../../../../../../row_27/catalogue_link/geometry/contour/NOTE.md)

This is a **conditional prediction** for the [retained comparison](../NOTE.md), release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. No positions, radii, passive masses, gravitational coupling or attraction were measured in that experiment.

## What would the observers compare?

Choose a common orthonormal frame in the blank reconstruction. Along each of its three axes, two opposite observers at distance $R$ record the initial inward acceleration of a freely released calibrated test body relative to a held station. Use the second difference of the signed local separation on the station's clock at release, with the same launch speed and nongravitational offsets in the blank. Alternatively use a calibrated static clock at $R$ and exchange frequency marks with a second at $2R$ on the same bearing. Take the first variation of the log of outer rate over inner rate after motion and transmission corrections. Average the six results with equal weights. The observers require independently surveyed stations. The six electrical contacts used to weigh the opening supply no such survey.

Assume the static linearized Einstein implication with $c=1$, the same blank subtraction, a regular interior, a flat asymptotic normalization and no independent harmonic tide. For a static clock lapse $1+\phi$, the time-time Ricci equation is $\Delta\phi=4\pi G(\rho+\sum_i p_i)$ at first order. Denote the signed effective measure on the right after removing $4\pi G$ by $\mu$. The Green function, the acceleration of a released clock relative to a held one and the clock comparison then give
$$
 \phi(x)=-G\int\frac{d\mu(y)}{|x-y|},\qquad
 a_{\rm in}(R,n)=\partial_R\phi(Rn),\qquad
 L(R,n)=\phi(2Rn)-\phi(Rn).
$$
Using the common blank spatial distances in this first-order calculation assumes the apparatus is calibrated in both arms. The spherical means outside the support are exactly $GM/R^2$ and $GM/(2R)$ by Gauss balance, with $M=\int d\mu$. No spherical symmetry of the source is required.

The numerical control puts the signed work terms into $\mu$ with no further contribution. It assumes the complete effective source lies within a ball of radius $d$, has $M=25/1224$ per active fraction and total variation at most $(1123/510)M$. A complete support and pressure proof could establish the same bounds without identifying each term. Zero **integrated** pressure alone gives no bound on its total variation. For a separately known remainder of variation at most $B$ use total variation $5615/124848+B$ and the actual total mass or its positive lower bound in the ratio. An unknown long-range source invalidates the compact estimate.

## The angular bound

For one unit of mass on $|y|=d$, write $q=d/R$, $t=n\cdot y/d$ and $D=1-2qt+q^2$. The normalized potential magnitude and inward derivative are
$$
 H=D^{-1/2},\qquad
 A=\tfrac12[D^{-1/2}+(1-q^2)D^{-3/2}].
$$
As functions of $y$ both kernels and their six-direction averages are harmonic inside the source ball, since their singularities are at the exterior stations. The extrema of each average occur on the boundary by the maximum and minimum principle. On a single ray the extremes of $A$ are $(1\pm q)^{-2}$.

At the boundary pair opposite rays. For either kernel let $F(t^2)$ be the pair mean. Expanding each inverse power in $2qt/(1+q^2)$ leaves only even terms with nonnegative coefficients. This converges for $q<1$, so $F$ is convex on $[0,1]$. The three squared direction cosines sum to one. The tangent at $1/3$ and chord from 0 to 1 give exact extrema
$$
 F(1/3)\le \text{six-direction mean}\le (2F(0)+F(1))/3.
$$
A body diagonal and an axis attain them. For the clock comparison subtract the interval for $H$ at $q/2$ from twice that for $H$ at $q$. This bounds the difference conservatively. If a positive kernel lies between $a,b$ and $V$ bounds the ratio of variation to total mass, signed averaging gives endpoints
$$
 \tfrac12\big[(a+b)\pm V(b-a)\big].
$$
For the release these are sharp over signed measures with only the stated support and mass budgets. Put all positive terms along the minimizing direction and all negative terms along the maximizing direction, or exchange the two.

| $R/d$ | One release | Mean of six releases | Mean of six clock comparisons |
|---:|---:|---:|---:|
| 2 | −1.693 to 6.137 | 0.7178 to 1.4055 | 0.8808 to 1.1588 |
| 4 | −0.044 to 2.462 | 0.9814 to 1.0231 | 0.9922 to 1.0095 |
| 5 | 0.172 to 2.085 | 0.9923 to 1.0094 | 0.9968 to 1.0039 |
| 10 | 0.581 to 1.480 | 0.9995 to 1.0006 | 0.9997 to 1.0003 |

All entries are multiples of the respective monopole. The table bounds angular sampling alone. At five radii the six-direction prediction has the stated accuracy for **any** placement in the ball. Larger distances only shrink the admissible source ball in normalized coordinates. A single direction is guaranteed inward for $R/d>V+\sqrt{V^2-1}$ by the same signed bound. A fitted strength would cancel from this table. Crediting the physical strength requires a separate prediction of $G$ and the mass units.

The [fixed-resolution adjustment](../volume/NOTE.md) moves work between contacts. Its enlarged variation ratio is at most $4299/1870$. At five source radii even that full interval gives a six-direction mean between 0.99196 and 1.00977 times the monopole. This uses the same conditional identification of the source. Holding voltage resolution fixed gives no value of the proper radius.

## An independent pressure check shared with the light test

Pair opposite null directions along the same three axes and integrate their Ricci contractions over the **same** region. Denote the paired means by $N_i$ and the integrated timelike Ricci reading by $T$. Closed light contours would require the finite end corrections and direction calibrations in the linked calculation. For a static linear reconstruction one can compare three oriented surveys through a common box. Complete coverage or a justified exterior correction is needed. The timelike flux uses the closed boundary of that box or a homologous surface with a measured correction. If the integrated stresses are $S_i$, the complete energy $E$ and $\kappa_g=8\pi G$, then
$$
 N_i=\kappa_g(E+S_i),\quad 2T=\kappa_g(E+\textstyle\sum_i S_i),
 \qquad \boxed{\tfrac12\sum_i N_i - T=\kappa_g E}.
$$
Opposite null probes cancel momentum. This integrated version of the [local sky comparison](../../../../../operational_coarea/sky/README.md) cancels pressure even for unequal principal stresses. It is a joint consistency check. One cannot use the same measured flux to fit $G$ and then credit the strength. The Lean file checks the frame, signed sums and pressure elimination. The harmonic argument and physical hypotheses are separate.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.exterior
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/readings.json"
python3 -B -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Exterior.lean")
~~~
