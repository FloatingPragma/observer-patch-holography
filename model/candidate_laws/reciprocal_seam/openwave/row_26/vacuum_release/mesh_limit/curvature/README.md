# A sharp local bound on the face generator

On every fully enrolled Level 3 and 4 site, and on every equilateral icosahedral subdivision with at least eight steps per original edge,

$$
\Gamma_2(f)(x)\ \ge\ \tfrac14 (Lf(x))^2.
$$

The constant $1/4$ is sharp. This is the graph curvature-dimension bound $\mathrm{CD}(0,4)$. The parameter 4 bounds a quadratic form. It assigns neither a physical dimension nor a gravitational curvature to the observers' surroundings.

[Local calculation](local.py) · [Chart and controls](measure.py) · [Reduced forms and exact pivots](readings.json) · [Lean proof](Gamma.lean) · [Independent checks](test_curvature.py)

## The local comparison

For a face with $d$ sides take $A_x=d/6$. The common seam between two faces has opposite orientations in their comparison lists. On the fully enrolled chart this makes

$$
 Lf(x) = \frac6d\sum_{y\sim x}(f(y)-f(x)),\qquad L=-A^{-1}C^TC
$$

for seam-by-face incidence $C$. This fixes the sign and scale. For example, on a replica with zero magnetic reading, a unit electric circulation on face $j$ predicts a first magnetic reading $(L\mathbf 1_j)(x)/3$ at $x$ under [c2](../../../../../SPEC.md#electric-seams). Thus observers can compare the coefficients through local signed returns. The certificate reads the oriented lists directly. It needs no elapsed proper time.

Use $\Gamma(f,g)=(L(fg)-fLg-gLf)/2$, $\Gamma(f)=\Gamma(f,f)$, and $\Gamma_2(f)=L\Gamma(f)/2-\Gamma(f,Lf)$. A constant rescaling $L\mapsto cL$ with $c>0$ multiplies both sides of the bound by $c^2$.

## Eliminate the second ring

Subtract $f(x)$ everywhere. Number the cyclic neighbors $y_i$, put $u_i=f(y_i)$ after this shift, $a=6/d$, $b_i=6/\deg(y_i)$ and $S=\sum u_i$. The sums of outgoing rates at every site are six, including the pentagons. Then $Lf(x)=a S$, $\Gamma(f)(x)=a\sum u_i^2/2$, and

$$
 \Gamma_2(f)(x)=\tfrac12(a S)^2-3a\sum_i u_i^2+
 \tfrac a4\sum_i b_i\sum_{z\sim y_i}(f(z)-2u_i)^2 .
$$

Indeed $(v-u)^2/4-u(v-u)/2=(v-2u)^2/4-u^2/4$. Summing the last term supplies $-3a\sum u_i^2/2$. The term from subtracting the center's $\Gamma$ supplies the other half.

Each link site sees the center, both cyclic neighbors, two shared outer sites and, if six-sided, one private outer site. A private site minimizes its square at $2u_i$. For a shared site between $i$ and $j$, use $b=b_i,c=b_j$ and a proposed value $v$ there. Its contribution divided by $a$ is

$$
 \frac{b(v-2u_i)^2+c(v-2u_j)^2}{4}=
 \frac{bc}{b+c}(u_i-u_j)^2+
 \frac{b+c}{4}\left(v-2\frac{bu_i+cu_j}{b+c}\right)^2.
$$

Dropping the final square gives the minimum. If extra identifications tie any outer readings together, minimizing the occurrences independently still supplies a lower bound.

## Three first rings

First take all $b_i=1$. After elimination, the excess $\Gamma_2-(Lf)^2/4$ is $(3a/2)Q_d$ where

$$
 Q_d=\sum_i u_i^2-2\sum_i u_i u_{i+1}+S^2/d.
$$

* **Pentagonal center.** $Q_5=\sum_i(u_i-2u_{i+1}+u_{i+2})^2/5$.
* **Ordinary center.** Put $s_i=u_i+u_{i+3}$ for $0\le i<3$. Then $Q_6=\sum_{i=0}^2(s_i-s_{i+1})^2/3+(\sum_{i=0}^5(-1)^i u_i)^2/2$, with $s_3=s_0$.
* **One pentagonal neighbor.** Choose that neighbor as $i=0$. Its missing private site had minimum contribution zero. Its rate rises to $6/5$. Add the following to the ordinary minimum.

$$
 \frac{4u_0^2+(u_1-2u_0)^2+(u_5-2u_0)^2}{20}
 +\frac{(u_0-u_1)^2+(u_0-u_5)^2}{22}.
$$

[Lean](Gamma.lean) proves the elementary identities and each reduced bound over the reals. The graph identification and the reduction from the generator are checked separately. The replay compares the original definition with the complete sum of squares on every coordinate vector and every sum of two distinct coordinate vectors. This checks all coefficients by polarization. A separate exact symmetric elimination checks both reduced matrices, allowing zero pivots only with zero remaining row.

At an ordinary or pentagonal center take the first ring all ones and the second all twos. The readings give $Lf=6$ and $\Gamma_2=9$. To test sensitivity, replace the center by a seven-sector fan with first values $(2,1,0,-2,-2,0,1)$ and use the minimizing second ring. Now $Lf=0$ and $\Gamma_2=-18/7$.

## Why the three cases suffice

Subdivide each original triangle into the equilateral lattice of edge count $K$. Original vertices retain five sectors. Interior vertices have six, and the two three-sector half-stars at any old edge join to six. The cyclic order around each neighbor forces the local incidence used above. Even without checking distinct second sites, replacing each $b_i\ge1$ by one in the completed-square formula lowers or preserves the result. The extra private site, if missing, can be added at its minimum. This already proves the bound from the angular links.

For the precise three local configurations when $K\ge8$, choose an original face containing $x$. Its three integer barycentric coordinates sum to $K$, so one coordinate is at least three. The five triangles around the corresponding original vertex form a five-sector fan. The chosen coordinate is $K-r$ at fan ring $r$ and drops by at most one per step until the outer rim. Thus the entire two-step neighborhood lies inside this fan.

* At $r=0$ the five sectors give the first case. At $r=1$ the original vertex occupies one of six neighboring slots. Its two outer shared positions are the remaining two neighbors of the original vertex. Its extra private position is absent. All other slots follow the ordinary triangular subdivision.
* At $r\ge2$ a two-step path can meet the fan center only at its endpoint. Develop the incident sectors in the triangular lattice, labeling angle in sector units by linear interpolation along each ring. A step away from the apex changes this label by at most one. Two paths of at most two steps each cannot identify two different lifts of a noncentral point, since four sector units are fewer than a full turn of five. The central endpoint, when present, is one point in the developed lattice. This gives exactly the ordinary second-ring incidences. The degree of a second-ring site never enters $\Gamma_2(x)$.

## Measured domain and replay

For release `20261203-electric-seams-v1`, seed 2026120113, the [receipt](readings.json) pins the run manifest and both archive SHA-256 digests. It uses the fully enrolled copies from the [release experiment](../../cone/README.md). No extension to the random enrollment mask is assumed.

| Level | Edge steps | Ordinary | Pentagonal | Beside a pentagon |
|---:|---:|---:|---:|---:|
|3|8|570|12|60|
|4|16|2,490|12|60|

The tests construct a separate $K=9$ graph directly from triangular coordinates, check its 812 sites and evaluate a rational signal via the generator product rule. Additional checks exercise translated origins, the sharp constant and the seven-sector failure.

From RER run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.curvature.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/mesh_limit/curvature/test_curvature.py
src="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/mesh_limit/curvature/Gamma.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$src")
~~~
