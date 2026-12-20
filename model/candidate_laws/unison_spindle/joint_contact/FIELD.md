# Can a field instrument predict a hand sign?

The [transfer test](FIELD_PLAN.md) uses Unison Spindle
for calibration and the [joint operation](PLAN.md) for
prediction. The final law remains open.

## 2a · What the receivers use

Use the opening contact for every selected hand. If both
ends use that contact in the same report count the field
reading once. At the lower address take the signed load
gain $f$, the mean $o$ of the two openings and the closing
$c$. At each corner take $z$ equal to two fifths of the
triplet imaginary trace minus three fifths of the doublet
imaginary trace. Use the delivered noisy channels.
This $z$ is a loop reading, distinct from the opening
contrast in the [hand calculation](METHOD.md).

Use the [electric balance](../../unison_loom/balance.py)
shared by the two operations. Each corner has a circuit
starting at its smallest home towards the smaller of the
two neighbours on that circuit. The column of $C$ for
that corner has absolute entry two divided by its degree
on each chosen contact it traverses. Use a plus sign if
the circuit travels from the lower address to the higher
and a minus sign otherwise. Keep columns in different
reports separate. Form

$$
 X=f+o-c,\qquad Y=Cz,\qquad K=3(13/25)CC^\top .
$$

Write $d$ for the unknown mean of $Y$. Test a common
nonnegative gain $b$ through the mean $bd$ of $X$.
The factor $1/3$ in the reference kick already enters
$C$, giving nominal gain one. This test takes the source
coefficient, the loop reader and the electric calibration
as supplied.

Condition on the preparation, opening differences and
the transaction words. The opening noises are independent
Gaussians of variance six in the [Collider
law](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js).
The mean error has variance three and is independent of
the difference. The separate closing error has variance
three. The two loop channel errors each have variance
three. The conditional covariances of $X$ and $Y$ are
therefore $6I$ and $K$ with zero cross covariance.
Two contacts may see the same corner. Use the full $K$.
Selection uses triggers and routes, never the values of
the hand signs. This calculation requires the stated
detector law and the absence of feedback from the mean,
closing and loop errors into later contacts.

### A test that does not need the loop drive

Set $v=b/(1+b)$. At the proposed gain use

$$
 R=(1-v)X-vY,\quad W=(1-v)Y+vKX/6.
$$

The residual $R$ has mean zero and its covariance with
$W$ vanishes. Joint Gaussian errors imply independence.
Conditional on $W$, the signed score $W^\top R$ has
mean zero and variance

$$
 V=6(1-v)^2 W^\top W + v^2 W^\top K W.
$$

Sum the scores and variances over preparations. Retain
a proposed gain if the squared score is at most the
variance times the squared two-sided normal cutoff.
Zero score and variance leave the proposal possible.
The score is quadratic in $v$ and the excess over the
squared test threshold is quartic. The [calculation](field.py)
keeps cells of width $1/65536$ if either endpoint excess
is below a guard. Use the sum of absolute second derivative
coefficients times squared width over eight to cover a dip
inside the cell. Add $10^{-10}$ times the sum of absolute
polynomial coefficients as a numerical allowance.
The endpoint one represents no finite upper limit.
Use every surviving interval for inference. Only the
point forecast uses the smallest positive finite root
of the signed score.

### Transfer to the new operation

First take the [earlier Spindle pair](../registration/BLIND.md)
on its learned branch. Divide both angles by the gain
estimate on [96 different Spindle settlements](../contact_phase/README.md).
Multiply that pair by the new field estimate on each
selection. The field errors are independent of the hand
draws given the settings. Test the resulting sign forecast
along both angular derivatives and the difference from a
stopped hand. The derivatives here only choose test
directions. Use centred differences of step $10^{-5}$.
As in the [common clock test](METHOD.md), normalize each
direction to norm at most one. Give each field interval
and each two-sided sign comparison risk 0.0005. The
thirteen tests together have risk at most 0.0065 under
their respective hypotheses. Level 1 is retrospective.

## 2b · What would agreement mean?

A forecast here is a point prediction conditional on the
meter reading. A miss can arise from noise in that reading.
For a separate interval on the conversion, divide **every**
allowed common triplet interval by every positive field
interval. Leave the quotient unbounded if the angle has
a surviving tail or the field range reaches zero. The
coverage uses both sets of risk allowances. No inversion
of the training angles enters this interval.

The field responds over a whole report while the joint
hand turns at its first comparison. These measurements
do not establish equal exposures. Even a successful
forecast at nominal gain one leaves a constant hand
rate possible. A calibration for proper duration needs
a test on different intervals and on shared returns.
