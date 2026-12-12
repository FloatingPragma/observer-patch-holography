# When can two surveys predict an inward release?

**The answer depends on the normal stress at the rim.** Identical spatial surveys can accompany inward, zero or outward release. When the rim has zero normal Einstein stress, two enclosing surveys predict the mean inward release in this example even while the interior stress changes in time.

[Exact replay](metric.py) · [Symbolic results](metric.json) · [Checks](test_dynamic_metric.py) · [Shell comparison](NOTE.md)

## An independent measurement of the acceleration

Use $g=\operatorname{diag}(-1,1,1,1)+\epsilon h$, in units with light speed one. Every result below is the coefficient of $\epsilon$ at zero. The perturbations can be used on any bounded time and spatial interval admitting this expansion. The observers label a round reference sphere of radius $R$. At release they let each member coast, initially at rest in the chart. They compare the areas of the resulting surface at equal short elapsed times on synchronized clocks. Its areal radius is $\sqrt{A_{\rm released}/(4\pi)}$. The acceleration is positive outward. Matching the initial area changes no first-order acceleration. Holding the area fixed *after* release would suppress the reading.

The replay obtains $a_i=-\delta\Gamma^i_{00}$ from the supplied metric. Each geodesic moves by $\epsilon a_i\,d\tau^2/2$ to leading order. Write $H=(h_{ij})$ for the spatial block, $D_{ij}=\partial_j a_i$ and $T=I-nn^T$. Pull back the spatial metric to the moving labels and differentiate its area element. This gives the independent reading
$$
 \bar a_{\rm areal}
 =\frac{1}{16\pi R}\oint \operatorname{tr}\!\left[T(\ddot H+D+D^T)\right]dA_0.
$$
First-order clock offsets affect the induced area only at second order about this static flat reference. The material surface may distort. The comparison gives a single angular mean.

A separate calculation differentiates the Christoffel symbols, forms the linearized Einstein tensor and integrates its components. A third integrates the spatial metric alone for $\delta V,\delta A$ at fixed chart radius. Exact angular averages of even monomials use $\langle n_x^i n_y^j n_z^k\rangle=(i-1)!!(j-1)!!(k-1)!!/(i+j+k+1)!!$. Odd powers return zero.

The receipt divides every surface or ball integral by $4\pi$. In that convention write
$$
 E=\frac{\int G_{00}}{4\pi},\quad
 B=\frac{R\oint G_{nn}}{4\pi},\quad
 P=\frac{\int\sum_iG_{ii}}{4\pi},\quad
 F=\frac{2\delta V-R\delta A}{4\pi}.
$$
Here $G$ denotes its first variation. The replay checks $F''=B-P$ and $-2R^2\bar a_{\rm areal}=E+B$ against the independently computed readings. The terms called energy and stress use curvature units. No material mass conversion enters.

## An evolving interior with the same spatial surveys

Inside the unit ball set $u=(1-r^2)^3$, $x=(x_1,x_2,x_3)$, and
$$
 h_{00}=b(3-r^2)+t x_1x_2 u,\qquad h_{0i}=t x_i u,\qquad
 H=(3-r^2)I+t^2u\operatorname{diag}(1,2,3).
$$
Outside, $h_{00}=2b/r,\ h_{0i}=0,\ H=(2/r)I$. Values and first derivatives agree across the sphere. The tests include the join at arbitrary bearing. There is no distributional surface layer.

For $R\ge1$, the survey gives $F=R^2-3/5+32t^2/105$. Comparing radii 2 and 3 at the same instant gives $2(F_3-F_2)/(9-4)=2=E$. Changing $b$ leaves both surveys and this result unchanged.

| $b$ | Normal term $B$ | $R^2\bar a_{\rm areal}$ |
|---:|---:|---:|
| −1 | −4 | +1 |
| 0 | −2 | 0 |
| 1 | 0 | −1 |
| 2 | +2 | −2 |

Only $b=1$ here gives a vacuum exterior. At the unit rim it has $P=-64/105$. Using the static trace shortcut would predict $-73/105$ for the acceleration. The independent metric calculation gives $-1$. The missing term is $F''=64/105$ in the source combination. This example tests how an evolving interior cancels from the exterior prediction.

### One boost can give the wrong sign

At $b=1$, take the event $t=1, x=(1/2,0,0)$, inside the evolving region. Compare $k=G_{00}$ with the contractions $k_\pm=G(u_\pm,u_\pm)$ along $u_\pm=(2,\pm\sqrt3,0,0)$. The replay obtains $k=15$. Assuming zero flux would give $(k_+-4k)/3=9(80\sqrt3-69)/64>0$. Using both directions gives $(k_++k_--8k)/6=-621/64$, equal to the direct normal component. This checks the [two-boost cancellation](Shell.lean) at an event with nonzero flux. Reading the contractions on a physical rim would require independently calibrated local measurements.

## Checks that distinguish a coordinate effect

* A pure change of spatial labels gives $h_{00}=0,\ h_{0i}=t x_i,\ H=t^2I$. The coordinate reading is $-R$. The released sphere has zero areal acceleration and all curvature integrals vanish.
* A polynomial with tidal anisotropy and a shift $q t x_i$ gives coordinate mean $-(1+q)R$, areal acceleration $-qR$ and $B=2(q-1)R^3$. At the origin at release time zero, the signed difference of two principal tidal readings is $-2$. A mean release prediction alone does not imply identical motion in each direction.

These are supplied metric controls. They test the dynamic implication, and do not establish a three-dimensional metric, geodesic clocks, a vacuum rim or an entropy-to-area calibration on Reciprocal Seam.

From the repository root with SymPy and pytest run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell
python3 -B -W error "$d/metric.py" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d/test_dynamic_metric.py"
~~~
