# Which change survives the first eight angular averages?

**The central response weakens within each L3 settlement.**
Equating that response directly to inverse squared radius would
give a larger effective radius late in all four histories.
The same decoding has trouble at label 3. We can test this
without assuming any particular cosmological expansion law.

[Follow-up plan](ANGULAR_PLAN.md) · [Reader](angular.py) · [All scores](angular.json)
· [Independent incidence check](test_angular.py)

## 1 · Measurements and calibration

Use the [two loop blocks](SECTOR.md) read by the same two
receivers from the full deliveries. On every ring $j$ at
each active label the real reports give an unbiased estimate
of the normalized central magnetic stiffness $K_j$. Its
conditional error variance is $97/300$. Keep the first two
multiplets from the [field instrument](../../unison_loom/relativity.py).
The supplied incidence $C$ maps oriented corner loops to edges,
$M$ is diagonal with entries degree divided by six, and

$$
 C^\top C V=M V\Lambda,\quad V^\top M V=I,\quad
 F=\sqrt M V,\quad P=CV\Lambda^{-1/2}.
$$

Use only the three and five angular modes immediately above
the constant. $\lambda_1,\lambda_2$ denote their two eigenvalues.
Each column of $P$ is a unit electric direction. Its curl is
given by $C^\top P$. The central magnetic second variation
at fixed other inputs, restricted to these columns, is

$$
 P^\top C M^{-1}\operatorname{diag}(K) C^\top P
 =\sqrt\Lambda\,G\,\sqrt\Lambda,\qquad
 G=F^\top\operatorname{diag}(K)F .
$$

The first expression checks the second using the contact
orientation in the delivered records. The matrix is a
prediction of the [local differential response](SECTOR.md).
The [launch comparison](IMPULSE.md) checks finite changes
on selected contacts. Neither calculation assumes a known
distance or supplies a measured continuous travel time.

## 2a · Is one number enough?

At each write project the vector of corner readings onto the
space spanned by the entries of $F_j^\top F_j$ after subtracting
their matrix trace divided by eight times identity. Its dimension
is 35 at both levels. If $G$ is a scalar matrix, the projected
mean is zero. The sum of squared projections divided by $97/300$
then has a chi-square law with 35 degrees per write. This allows
a different scalar at every write. A [blank](SECTOR.md) uses
the opening average against the preceding closing.

For positivity of a window average, take the full map from
corner readings to matrix entries. Its rank is at most 36.
Multiply the noise standard deviation of the window mean by
the largest singular value and the upper chi quantile at 36
degrees. This bounds the Frobenius error and hence the
eigenvalue error. Test the minimum eigenvalue against it.
All tails here use 0.01 across 200 × 256 comparisons, giving
a one-sided Gaussian multiplier 5.0735. These bounds condition
on the transactions and preparation, including the stop.
They apply to independent loop detector errors.

| Labels | Positive window mean L2 | Scalar rejected L2 | Positive window mean L3 | Scalar rejected L3 |
|---|---:|---:|---:|---:|
| 2–8 | 125/176 | 3/176 | 4/4 | 0/4 |
| 9–24 | 174/176 | 20/176 | 4/4 | 1/4 |
| 25–64 | 144/165 | 56/165 | 4/4 | 4/4 |
| 65 through stop | 76/92 | 55/92 | 4/4 | 3/4 |

Windows end at the earlier stop. No blank rejects. Positivity
of the broad average can coexist with [negative short directions](NEGATIVE.md).
The [directional sky](SKY.md) tests an alternative to a scalar
description.

## 2b · Conditional change of scale

Take $G_i$ to be the diagonal block on multiplet $i$ and
$\bar K_i$ its trace divided by its dimension. Remove any common
intercept and define the normalized slope

$$
 B = \frac{\lambda_2\bar K_2-\lambda_1\bar K_1}
              {\lambda_2-\lambda_1}.
$$

This is a weighted average of $K_j$ at both levels. The smallest
weights are 0.00581 and 0.00141. The standard deviations per
write are 0.04477 and 0.02252. Using the same weights on the
two separate sectors gives a sign reversal of the difference
between 2–8 and 65 onward on 24 L2 and three L3 histories.

Here is one proposed observer calibration. Identify the
instantaneous angular stiffness slope with that of a round
field, with the first two continuum eigenvalues 2 and 6.
Use the fixed electric term and $h=1/3$ per active write.
In light travel units this assigns

$$
 R^{-2} = h^2(\lambda_2-\lambda_1) B /4,\qquad
 R=R_0/\sqrt B,\qquad R_0=6/\sqrt{\lambda_2-\lambda_1}.
$$

$R_0$ is 8.358 at L2 and 16.411 at L3. These are calculated
normalizations. The slope is for the instantaneous magnetic
operator. The [frequency inferred between samples](../dipole_clock/BANDS.md)
has separate interpolation and aliasing issues. The clock test
uses the close but distinct arithmetic average of $K_j$.

| History | Mean $B$ at 2–8 | Mean $B$ from 65 | Effective late / early radius | Simultaneous interval |
|---|---:|---:|---:|---:|
| L3-1804 | 0.575 | 0.325 | 1.331 | 1.266–1.396 |
| L3-2804 | 0.595 | 0.443 | 1.159 | 1.096–1.223 |
| L3-3804 | 0.575 | 0.391 | 1.212 | 1.154–1.270 |
| L3-41004 | 0.583 | 0.385 | 1.230 | 1.172–1.288 |

Intervals are rounded. They use separate extreme allowed
window means. The effective radius in a window uses its mean
inverse squared radius. This implies growth between some two
labels under the calibration. It does not require monotonic
growth. On 82 of 92 L2 histories reaching label 65 the slope
decreases significantly, and 69 give a ratio interval above
one. The [clock signs](HANDS.md) challenge a direct conversion
of this kind of change into clock rate. A medium or changing
field normalization could also cause the slope to change.

## Can the same calibration start at the first opening?

**Cuts of one light cone.** Take $R$ as angular diameter distance
on a twist-free uncausticked pencil, assume null convergence,
and leave the relation between the label and affine parameter
arbitrary and monotone. Then $R$ is concave in affine parameter
by optical focusing. On every L3 history $B_3>B_1$ and
$B_3>\bar B_{65+}$ at simultaneous resolution. Thus some later
cut has a larger radius than cut 3, as does cut 1. That is
incompatible with concavity. [Contrast bounds](ball.json)
use the two early labels separately. Starting instead at label
2 leaves only L3-3804 resolved for this test.

**Comoving shell.** A different proposal places the same
measurements on a fixed comoving shell in a homogeneous isotropic
three-space. Allow any scale history $a(t)$ and constant spatial
curvature parameter $k$. Take proper time to advance uniformly
per active label. With $R=a S_k(\chi)$ and $f=\log R$, a null
vector normalized by its time component has

$$
 \mathrm{Ric}(l,l)=2[k/a^2-f''],\qquad
 k S_k(\chi)^2\le1.
$$

The first identity follows by adding the timelike and radial
orthonormal Ricci components of the homogeneous metric. Thus
null convergence implies $f''\le1/R^2$. Assume the trace bound
$B\le1$ continues between writes. This makes $f''\le M=1/R_0^2$.
Flat and open slices instead allow $M=0$ without that assumption.

Use labels $i<3<j$ and $w=(j-3)/(j-i)$. Concavity of
$f-Mt^2/2$ and the arithmetic-geometric mean inequality imply

$$
 B_3\le e^{M(3-i)(j-3)}[w B_i+(1-w)B_j].
$$

Test the linear contrast using its full detector variance
for $i=1,2$ and $j=4,\dots,8$. At least one comparison fails
for 70 L2 and four L3 histories with $i=1$. With $i=2$ only
three L2 histories and L3-2804 and L3-3804 fail. This test
uses no fitted expansion function. It is a restriction on
these particular readings of the slope.

**Why keep the cap?** An equatorial shell in a closed geometry
can hide a deep minimum between samples. On a single interval
$h(t)=\log[\epsilon\cosh((t-t_{\rm mid})/\epsilon)]$ has
$h''=e^{-2h}$. For small $\epsilon$ it is very low in the
middle and very high at the endpoints. On each half take a
smooth concave minimum of $h$ and the desired endpoint log
radius. Convolving the minimum function in their difference
with a symmetric smooth probability density of small compact
support gives a value $f\le h$ with slope in $h$ between zero
and one, equal to the minimum outside the transition. Then
$f''\le h''\le e^{-2f}$. The pieces agree near the middle and
are constant near the endpoints. This permits arbitrary positive
samples while breaking the cap. The clock, support of the
decoder and relation to the physical ruler all matter.
