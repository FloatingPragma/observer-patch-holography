# Where the unchanged geometry fails

**2b · Exact exclusion on specified cuts.** Keep the equilibrium reference for both source and geometry. Use the [same calibration](PROOF.md) with the ideal rate. A common reference event and ten frames with vanishing extrinsic corrections are part of this test. It does not exclude arbitrary four-geometries with different event identifications or measured extrinsic terms. The [fresh central reference](CENTRE.md) changes the geometry comparison and passes this local test.

[Arithmetic](frames.py) · [Checks](test_readings.py) · [Rim calculation](volume.py)

## A common two-plane and the eleventh normal

Write $z=4/(3\pi)$, $E=\pm d^2/36$, $\lambda=|b|^2$ and $v=E\lambda/168$. At the common origin of a cut,
$$
 Q=\tfrac12+w,\quad w=\frac{zv}{1+4v^2},\qquad \nabla Q=0,\qquad
 H=\nabla^2Q=-w I-D bb^\top,\quad D=\frac{zE(1-4v^2)}{14(1+4v^2)^2}.
$$
Let $P=2Q$. On the unit background let $e_i,e_j$ be two orthonormal axes. In the full Fisher ruler their sectional curvature is
$$
 K_{ij}=\frac1P-\frac{H_{ii}+H_{jj}}{P^2}
       +\frac{2(H_{ii}H_{jj}-H_{ij}^2)}{Q(1-Q)P^2}.
$$
The first two terms follow from the conformal exponent $\frac12\log P$ at a critical point. For the additional metric $2dQ\otimes dQ/[Q(1-Q)]$ write it as $dF\otimes dF$ with $F'=\sqrt{2/[Q(1-Q)]}$. Its graph has horizontal tangent there and second fundamental form $F'H$. The Gauss determinant gives the last term. The product of independent marks uses only the first two terms.

In the two opposite X tilts the plane of Y and Z is shared. Its squared projection of $b$ is $16/25$ in both. If their cuts are totally geodesic there, both must read the same sectional curvature. Also the three-plane sum $J=\sum_{i<j} K_{ij}-3$ must be one quadratic form on the eleven unit normals when the normal extrinsic contributions vanish. Test this by predicting the last reading from the first ten.

| Metric on the cut, $d=7/128$ | $K_{YZ}(+X)-K_{YZ}(-X)$, positive drive | Ten minus eleventh $J$, positive drive | Ten minus eleventh, signed half-difference |
|---|---:|---:|---:|
| Full Fisher | $4.44375\,10^{-12}$ | $-1.38686\,10^{-11}$ | $5.70955\,10^{-16}$ |
| Independent marks | $-4.44383\,10^{-12}$ | $1.38695\,10^{-11}$ | $3.39016\,10^{-16}$ |

These nonzero discrepancies are algebraic, far below count resolution. [The certificate](frames.py) encloses $\pi$ by the alternating series for $16\arctan(1/5)-4\arctan(1/239)$ and uses rational arithmetic. The first omitted term bounds each remainder. For these cases $0<z<1/2$, $|E|\le1/36$, $\lambda\le4$, $|w|<.001$, $|D|<.002$, $|\partial_z w|<.001$, $|\partial_z D|<.002$. Substitution in the displayed formula bounds the derivative of each curvature and of the three-plane sum by 1. The sum of absolute weights in the held residual is less than 6. The resulting uncertainty before decimal display is below $4\,10^{-58}$.

## Holding the volume exactly fixed

For the small-ball test at the pole take the sharp rest setting and unit gain. For geodesic balls matched in volume the ratio of the signed area coefficient to the unchanged action ticket is
$$
 \frac{J(E)-J(-E)}{2z E/7}.
$$
This is the [small-ball identity](../matter/BALANCE.md) before taking any drive limit. At $E=1/36$ the certified ratio is **.999999740878436** for independent marks and **.999999563599775** for the full ruler. Both differ strictly from one. The ratio tends to one with the drive. Exact stationarity at the reference is consistent with a finite failure.

Independently the [numerical calculation](volume.py) moves both *coordinate* rims to the same target volume in the independent-mark geometry. Solve for $x_\pm$ with
$$
 \int_0^{\arcsin x_\pm}\sin^2\theta\,
      \langle(2Q_\pm)^{3/2}\rangle_\theta\,d\theta
 = I(\arcsin R),\qquad I(\chi)=(\chi-\sin\chi\cos\chi)/2 .
$$
The integrand is positive in the interior. At the solved radii compare $x_\pm^2\langle 2Q_\pm\rangle$. These are round coordinate cuts, which need not be geodesic spheres in the driven metric. At the ideal reference rate the negative area secant minus the entropy slope is about $-1.17\,10^{-13}$ at $R=1/8$ and $-2.01\,10^{-10}$ at $R=4/5$. These numerical checks are smaller than both calibration and counting errors. The nonzero shrinking-ball result rests on the rational calculation above.
