# How much can changing the action help?

**2a · The paired electric and loop errors limit the action.**
Use the [same vacuum, smearing, gain and simultaneous pointer](FIELD.md).
Require the total covariance to match the native one exactly.
Allow arbitrary correlations within the electronics, independent
of the field and its auxiliary oscillators.

[Exploratory design](SCALE_PLAN.md) · [Reader](scale.py) ·
[Results](scale.json) · [Checks](test_scale.py)

## A necessary single-cut inequality

Whiten the three reports on one cut by their native standard
deviations. Write $L_w$ for the corresponding instrument
matrix and $F$ for the two-by-two vacuum covariance per
unit action after adding the auxiliary. The pointer alone
has covariance $\kappa R R^T$, where
$R=\sqrt{6h/v}\,L_w F^{1/2}$. Independent additive noise
has positive semidefinite covariance. The largest eigenvalue
of $R R^T$ therefore gives an upper bound on $\kappa$ through
$\kappa\lambda_{\max}\le1$. The [two-dimensional check](scale.py)
uses $R^T R$ instead. The largest eigenvalues are 6.17703
and 15.02875. Both bands must fit, so

$$
 \kappa\le\kappa_* = 0.06653914464\quad\text{(rounded up)}.
$$

The calculation uses the unrounded value. Correlations across
cuts can only tighten this necessary condition. We need no
assumption that the endpoint itself works for the whole run.
This is a bound on an exact reading with this apparatus. An
approximate statistical fit need not attain exact covariance.

## 2b · Compare with the maximum hand entropy

Keep the other assumptions of the [conditional register](CAPACITY.md).
Changing the same action in the area price makes its hand
allowance $c_i=2m_i\log 2\,(6h\kappa_*/v)/\pi$ largest at
this endpoint. For each paired cut form a weight

$$
 w_i=\frac{\operatorname{sign}(g_i)\max(|g_i|-c_i,0)}{s_i^2}.
$$

On the early cuts $g_i$ is the predicted difference in
costs from the settings, and $s_i^2$ its forecast variance
including the quadratic term. On the two complete histories
use only the [independent opening proxy](HISTORY.md) dotted
with the electric gradient, and the squared gradient norm
for $s_i^2$. The latter construction needs no field replay.
The two kinds of weights yield different numerical units.

Include the observations only through the quadratic
difference of measured values with its [full covariance](CAPACITY.md).
Retain the hand allowance even on noisy directions.
For all 16 comparisons together take
$\tau=\log(5\times16/0.01)$ in the same concentration bound.
The readings and bounds on their error are independent
of the action in the exact model. Holding the weights
fixed, decreasing the action only shrinks the allowed
interval. One strict discrepancy at the upper endpoint
therefore excludes the whole action range for that comparison.
This argument uses no scan through actions.

## Which discrepancies remain?

Intervals below use the simultaneous lower limit on the
weighted gap and the upper limit allowed by the hands,
rounded outwards. Cuts with zero weight do not contribute.

| Set | Ordinary cuts | Lower limit | Hand limit | Corrected cuts | Lower limit | Hand limit |
|---|---:|---:|---:|---:|---:|---:|
| Original | 71 | 32.35 | 47.67 | 217 | 175.81 | 109.42 |
| Clock | 17 | −12.36 | 9.28 | 67 | 8.46 | 29.33 |
| Validation | 72 | 28.80 | 38.99 | 280 | 209.62 | 133.42 |
| Receivers | 102 | 32.05 | 55.69 | 325 | 253.34 | 160.76 |
| Earlier 136 | 262 | 170.57 | 151.62 | 889 | 792.89 | 432.91 |
| Additional 31 | 50 | 5.10 | 20.19 | 169 | 108.17 | 72.00 |
| L2-741175 | 297 | 20.13 | 409.21 | 372 | 208.84 | 352.17 |
| L2-806093 | 87 | −155.06 | 131.19 | 119 | −127.17 | 124.21 |

The earlier union excludes both balances across the
instrument's action range. The additional panel also
excludes the corrected balance. The ordinary reading in
the additional panel, both clock-panel readings and both
single-history comparisons are inconclusive at the largest
allowance. The union is a test of a common prediction on
every contributing preparation. No receiver observed
that union.

The inference requires the first radial profiles, the
scalar as sole source, the linearized constraint, one
action for the field and the area price, linear averaging
of the two area costs and the proposed entropy register
on an admitted fixed-volume variation. Altering the
apparatus or the record boundary requires new checks.
There is no conclusion that the repair law must change.
