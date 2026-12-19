# Does a time profile predict the spread of a single transfer?

**1 · Records.** Keep [the first selected transfer](EARLY_PLAN.md),
same two deliveries, aligned origin labels and 64 subsequent
writes. Use each electric opening mean and each real component
of the loop readings once per comparison. Prior work has used
these histories. The late forecast has failed a numerical
stability test. The early calculations have run, but we have
yet to inspect their scores for this plan.

**2a · Detector.** Take the omitted-transfer predictor $p^0$
of each later reading. Use the measured excess
$R=(Y-p^0)^2-3$ in detector units. Its conditional expectation
is the squared discrepancy of this predictor's mean, given
the signed transfers and first opening differences. No full
forecast or field value is required for $R$. Resolving that
discrepancy still has to be interpreted in conjunction with
the full and shifted controls. Check the omitted prediction
against the independent numerical method across the whole
window before crediting the comparison. This is a test of a
conditional response estimate on real meters. No independent
alternate realization of the same universe is available.

**2b · Geometric comparison.** Predict the mean of $R$ by
$A/(1+\exp((b+m d-T(h))/w))$. Use delay $h$ after the source,
$T(h)=h+\eta h^2/128$. Assume fixed stations and equal label
rates. The conversion with $\eta<0$ describes a growing optical
scale. It could also describe changing material response.
The model is a phenomenological onset and plateau, with no
claim of an exact Green function. Use the following distances.

* No location, $d=0$.
* Shortest number of corner steps from the two source corners,
  divided by ten. An edge uses its nearer corner.
* Arc on the unit sphere, measured from the midpoint of the
  source side. Use normalized edge midpoints for electric
  and actual corners for the loop. Supply the existing
  round geometry from the delivered faces.
* Straight chord through the unit ball between those same
  points.

Set $\eta=0$ for all four. Also fit $\eta$ separately for
the last three. Use $0\le A\le25$, $0\le b\le64$,
$0\le m\le100$, $0.25\le w\le32$, $-0.95\le\eta\le1$.
Fit each instrument separately, by least squares on 717002,
818010 and 919006 pooled. For computation on training only,
group distances by rounding to the nearest 0.005. Use the
mean distance per occupied bin. Use several fixed starting
points, report the fitted parameters. No geometric choices
or readings from 1020040 enter training.

Predict every reading on 1020040 using the resulting curves
at the exact distances. Compare the average squared errors
of all 21 pairs for each instrument. Keep all results.
Use total error 0.01 over 42 comparisons. Condition on
training, recorded drives and ideal signals. For each
difference use a two-sided sub-gamma bound on a weighted
sum of noncentral Gaussian squares. Allocate half the error
to upper bounding its variance by projection of the measured
vector onto the unknown signal direction. Give the argument.
No clipping or rescaling with target outcomes. A preference
compares these models solely on this observation window.
An intrinsic lag on a surface, nonlinear growth of sensitivity
and an interior path can give overlapping time profiles.
