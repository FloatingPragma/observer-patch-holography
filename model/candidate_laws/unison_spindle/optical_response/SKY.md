# A directional prediction using eight angular modes

**Some withheld readings are predictable.** The new sky model
learns a directional response from the even active labels of a
single history. On L3-1804 the prediction for the odd labels
survives an absolute check in all four windows and decisively
beats a direction-independent description in the last one.
When asked instead to use earlier labels to predict later ones,
the same constant-in-time forecast misses the last window in
every L3 history.

[Plan](SKY_PLAN.md) · [Initial calculation](sky.py) · [Results](sky.json)
· [Follow-up](SAMPLING.md) · [Detector calculation](sampling.py)
· [Results](sampling.json) · [Independent checks](test_angular.py)

## 1 · What is withheld?

Take the [same angular response matrices](ANGULAR.md) on the
actual unpulsed Spindle histories. Average the matrices for
even labels in a window. Withhold all odd answers from that
fit. Separately fit the first half in time and withhold the
second half. Divide the window by count, giving the extra
label to the test half. A one-label window gives no test.
The archive was previously used, including its unsplit
diagnostics. Only the prediction inputs are separated.

## 2a · A smooth function and two detectors

Use real spherical harmonics orthonormal in $d\Omega/(4\pi)$.
The three dipoles and five quadrupoles form a vector $Y$.
Align each discrete multiplet by the closest orthogonal
transformation to the corresponding weighted samples of $Y$
in the [supplied round chart](../../../archived_laws/unison/round_screen/geometry.py).
Fit a real function $k$ of angular degrees zero through four.
No higher degrees enter products of two of these harmonics
on the round sphere.

* The first detector predicts $\langle kYY^\top\rangle$ by
  integration. Six Gauss nodes in the cosine of the polar angle
  and thirteen equally spaced azimuths integrate the required
  products. It leaves significant errors in the remaining
  eleven matrix directions in four L3 even-to-odd tests.
* After seeing those errors, use the actual samples $n_j$
  and the aligned rows $F_j$ of the two discrete multiplets.
  Predict $\sum_j k(n_j)F_j^\top F_j$. This correction is
  determined by the receiver's layout. It keeps 25 coefficients
  and addresses all 36 independent matrix entries. Higher
  harmonics could now affect these samples. Their omission
  remains a model assumption.

In each case flatten the eight by eight matrix and whiten the
measurement error with the SVD of the map from corner reports
to matrix entries. In the resulting coordinates the single-label
error covariance is $(97/300)I_{36}$. Fit by least squares in
these coordinates, keeping all 25 singular directions. Use
the resulting forecast without amplitude adjustment. Bounds on
the fitted sky come from a grid of angular covering radius
$\pi/96$, with gradient bounded by

$$
 \sum_{\ell=1}^4\sqrt{\ell(\ell+1)(2\ell+1)/2}\,\|c_\ell\| .
$$

This follows by Cauchy–Schwarz and the differentiated addition
formula in one tangent direction. The bounds are numerical
bounds for the fitted function. They contain no allowance for
its statistical distance from an underlying sky.

## 2b · What can the observer distinguish?

Let $x$ be the held mean, $f$ the forecast, $P$ the projector
onto the 25 directions and $w$ the part of $f$ orthogonal to
the response to a constant. Put $v=97/(300 n_{\rm test})$,
and $u$ the analogous training variance. The tests use the
independent Gaussian detector errors conditional on the
opening differences and transfers.

* **Direction.** The log score $(w\cdot x-\|w\|^2/2)/v$
  tests an arbitrary scalar response. Its exponential has
  expectation one under that null, conditional on the fit.
* **Absolute prediction.** The squared residual
  $\|x-f\|^2/v$ has 36 chi-square degrees of freedom if the
  issued forecast is the test mean. A pass means the error
  is unresolved at the stated threshold.
* **Common model.** The sum
  $\|(I-P)x\|^2/v+\|Px-f\|^2/(u+v)$ allows for training
  noise when testing a common mean in the 25 directions.
  Its reference is also chi-square with 36 degrees. The
  first term alone has 11 degrees for any test mean in the
  model.

The first calculation covers the four L3 and eight included
L2 histories with log cutoff 11.94 and absolute cutoff 85.54.
The second covers the 180 histories, using 0.01 across
200 × 4 × 2 × 16 comparisons. The log cutoff is 14.76 and
the absolute cutoff is 94.41. These are exploratory families.
A model can predict the direction and miss the magnitude.

| Sampled detector | Windows tested | Positive fitted sky | Direction resolved | Absolute error unresolved | All three |
|---|---:|---:|---:|---:|---:|
| L2 even to odd | 606 | 581 | 105 | 560 | 94 |
| L2 first to second half | 606 | 583 | 28 | 252 | 9 |
| L3 even to odd | 16 | 16 | 6 | 13 | 3 |
| L3 first to second half | 16 | 16 | 6 | 4 | 0 |

For comparison the initial continuum detector met all three
conditions in two of the 16 L3 even-to-odd tests and none
of the forward tests. The cutoffs differ. At the stricter
numerical residual cutoff 85.54 the sampled detector still
has three L3 windows meeting all three conditions with the
higher log cutoff 14.76.

| L3 final window | Even to odd log score | Squared residual | Forward log score | Squared residual |
|---|---:|---:|---:|---:|
| 1804 | 263.48 | 82.78 | 143.35 | 1,999.99 |
| 2804 | 6.40 | 85.47 | 6.97 | 183.56 |
| 3804 | 336.15 | 79.17 | 213.82 | 1,553.25 |
| 41004 | 397.18 | 155.23 | 297.37 | 1,783.55 |

On L3-41004 the last odd-label residual outside the 25
directions alone is 87.80 against 51.14. Even a perfect fit
to the other directions would leave this error. On L3-2804
the successful directional comparison is at labels 25–64.

The [radar examples](RADAR.md) take the fitted multiplier as
a geometric input. A continuous susceptibility can also be a
material response. This experiment does not identify an area
radius, a bulk geometry or a quantum vacuum.
