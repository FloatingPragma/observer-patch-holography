# A moving vacancy seen by another instrument

**On L3-1513001, observer 0 can follow the last vacancy for 3,630
closes and distinguish its electrical response from that of the two
remaining doubles.** The reading survives an arbitrary constant
offset and linear contamination by the doubles at the same angular
degree. L3-1503001 is inconclusive. Both histories use the
[settled deliveries and clocks](README.md) at 0 and 1279.

[Plan](LIGHT_PLAN.md) · [Path and meters](sky.py) · [Reader](light.py)
· [Results](light.json) · [Checks](test_radius.py)
· [Optical examples](CONES.md) · [Replay](REPLAY.md)

## 1 · What persists?

Take the final interval with one vacancy and a following opening.
For each comparison of the vacancy after the first selected close
match the two reports including slot, neighbour and incoming and
outgoing loads. A move hands the next slot to the other address.
Check every subsequent close against the unique vacancy in the
transaction record. Stop before the cancellation write. No identity
through like-charge meetings is needed for the **sum** of the
positive population.

| Start | Active closes | Doubles | Matched contacts | Moves | Distinct close addresses |
|---|---|---:|---:|---:|---:|
| 1503001 | 161–271 | 7 | 348 | 170 | 66 |
| 1513001 | 888–4,517 | 2 | 11,417 | 5,716 | 937 |

This identifies a moving load discrepancy. It does not establish a
rest mass, a free worldline, a stable particle after cancellation
or a Standard Model species.

## 2a · Can the receiver read both contributions?

Supply the normalized face-centre directions $(x,y,z)$ from the
[round chart](../../unison/round_screen/geometry.py). For each home use

$$
 Z_1=(x,y,z),\qquad Z_2=(\sqrt3xy,\sqrt3yz,\sqrt3xz,
 \sqrt3(x^2-y^2)/2,(3z^2-1)/2).
$$

Each block has pointwise norm one. Put $Z=(Z_1,Z_2)$. Compare the
next opening means $y_t=Y_t^\top D^\top Z$ with the transaction
prediction $p_t=(q_t-q_0)^\top Z$. The conditional noise covariance
is $V=3Z^\top DD^\top Z$ by the [opening noise argument](README.md).
This time the angular functions are smooth real harmonics.

For either population and degree, take the signed sum of its rows
of $Z$. Remove its mean and project off the centred temporal
columns of the other population at that degree. Let the residual
be $r$. The gain $\langle r,y\rangle/\|r\|^2$ has standard error
$\sqrt{\mathrm{tr}(r V r^\top)}/\|r\|^2$ with the corresponding
block of $V$. Any fixed linear mix of the other columns cancels.
Each entry below gives the gain and one conditional standard error.

| Start | Vacancy dipole | Doubles dipole | Vacancy quadrupole | Doubles quadrupole |
|---|---:|---:|---:|---:|
| 1503001 | 0.406 ± 0.872 | 0.490 ± 0.315 | 1.125 ± 0.816 | 1.472 ± 0.407 |
| 1513001 | 0.987 ± 0.073 | 0.937 ± 0.056 | 1.125 ± 0.087 | 0.916 ± 0.064 |

All eight five-error intervals contain one. Only the four on the
longer history exclude zero. For the vacancy dipole, take an
orthonormal basis $U$ of the three residual time columns. The
smallest singular value of $U^\top y V^{-1/2}$ is 0.070 on the
short history and 5.724 on the long one. If the mean lies in a
fixed plane after projection, there is a fixed unit normal in
whitened coordinates. Its image has three standard Gaussian
components and bounds the smallest singular value from above.
The chance of exceeding five under this null is at most
$P(\chi_3>5)<0.00001545$. Combining two such tests and ten
two-sided five-error intervals including the contrasts below costs
less than 0.0000367 under the fixed conditional model. These are
retrospective comparisons. A curved two-dimensional screen can
also yield a rank-three dipole. The result identifies no radial
coordinate.

## 2b · A conditional prediction for light

Let $C_l=\sqrt{(2l+1)/(4\pi l(l+1))}$ and
$\phi_{lm}=-C_l\nabla Z_{lm}$. The eight vector harmonics are
orthonormal on the round sky. The [finite Gram check](test_radius.py)
also uses equal weights on the 1,280 directions. Products of their
projected gradients restrict to polynomials of degree at most four.
Averaging over proper icosahedral turns kills the nonconstant
harmonics through degree four. Indeed averaging
$1+2\sum_{j=1}^l\cos(j\theta)$ at angles $0,\pi,2\pi/3,2\pi/5,4\pi/5$
with multiplicities $1,15,20,12,12$ gives zero for $1\le l\le4$.
This explains the quadrature. It supplies no physical area.

Try the following interpretation of the same records. Assign to
each aligned cut a past light cone of observer 0. Let $g_t$ be
a signed integrated angular flux. Assume its coefficients in
$\phi$ are $e$ times the ideal $Cy_t$ readings up to time-independent
offsets. The physical conversion $e>0$ is common. With $b$ the
time-centred $Cp$, put $B=\sum b^2$ and
$L=(|\langle b,Cy\rangle|-5\,\mathrm{SE})_+$.
On the error event, Bessel and Cauchy–Schwarz imply

$$
 \sum_t\int |g_t|^2\,d\Omega \ \ge\ e^2 L^2/B.
$$

The offset cancels in the contrast. The inequality concerns the
absolute field energy, even with an unknown static component.
On 1513001 the contrast is $1835.943\pm57.350$, $L=1549.191$,
$B=1897.315$ and $L^2/B=1264.942$. On 1503001 the lower bound
vanishes.

For an optical prediction take twist-free rays with affine
coordinate $r$, tangent $k$ normalized at the observer, and angular
diameter distance $w(0)=0$, $w'(0)=1$. Assume no caustic through
$R$, screen metric $w^2\gamma$ with unit sky metric $\gamma$,
and $g=\int_0^R w f\,dr$ with $f_A=F(k,e_A)$ in a unit transverse
frame. Let $\kappa>0$ and assume $R_{kk}\ge\kappa|f|^2$ in
stress-normalized Maxwell units. This last inequality is a
**gravity premise**. By the optical equation
$w''=-(|\sigma|^2+R_{kk}/2)w$, one has $0<w\le r$ away from
the tip. For $d=1-w'(R)$ and $W=\int_0^R w\,dr$,

$$
 d\ge\frac{\kappa}{2}\int_0^R w|f|^2\,dr,\qquad
 R^2 d\ge 2Wd\ge\kappa |g|^2 .
$$

Thus the **average of $R^2d/(\kappa e^2)$ over the 3,630 cuts
and solid angle is at least 0.02773** under these hypotheses.
At least one ray attains the same lower bound. The outer affine
range can vary by cut. This averages distance slopes, which differ
from a derivative of the total area. For a distorted screen
$w^2c$ with the same angular determinant and
$g^A=\int c^{AB}F_{rB}\,dr$, a uniform upper bound $K$ on the
largest eigenvalue of $c^{-1}$ relative to the sky multiplies
the left side by $K$. An uncontrolled distortion loses this
calibration.

[Six Lean results](Cone.lean) prove finite inequalities for the
error allowance, weighted rays, angular projections, joint bound
and existence of a qualifying ray. The continuous optics, stress
law and identification of the reports with these integrals remain
hypotheses. [Perlick's review](https://link.springer.com/article/10.12942/lrr-2004-9)
gives the optical framework. This calculation measures no focusing,
area balance, elapsed photon time or independent angular scale.
[Two continuations](CONES.md) show explicitly what remains free.
