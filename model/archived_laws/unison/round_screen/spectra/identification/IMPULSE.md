# What can one launch calibrate?

**2a · Response calibration for Unison Arc.** In each settlement,
home 0 and the last home receive the same active rate records.
Subtracting the quiet rates from the pulse rates cancels the shared
noise. This calculation on the law supplies a local response rule for
a separate signalling experiment. The rule assumes that contacts in
each class are equivalent. Without that assumption another rule can
pass the launch test and give a false reply. Arc is the reference law.
The final law has not been found.

See the [ordinary launch](SINGLE.md) and [separate calibrations](STANDARDS.md)
for tests using independently seeded records.

[Reader](impulse.py) · [Fits and predictions](impulse.json) ·
[Tests](test_impulse.py) · [Two clock calibrations](UNITS.md) ·
[Remote launches](RANGING.md)

## Two preparations for each load journal

Use every [pulse delivery](FLIGHT.md#replay) and its
[quiet partner](README.md#replay). Both receivers check the active
copies. Require the same load journal, private signs, stop and reporting
addresses. The pulse adds $2^{18}$ at the first corner of home 0 at the
first opening. Take the difference of the rate reports and divide by
this impulse. Each shared origin enters once. The common random inputs
of the campaign matter here. A fresh, independently noisy preparation
would require another error analysis.

For the [three strokes](../../../candidate.py) the imprecisions and
recoils cancel in the paired difference. The opening side contrast
that allocates a spare is independent of the common displacement.
The recorded transfers agree. Let $x_t$ be the normalized displacement
after drift $t$ in a derivation of the response, starting at $x_{-1}=0$.
Let $y_t$ be the measured rate difference, indexing the launch by 0.
The combined half kicks see the same position, giving

$$
 x_t=x_{t-1}+h y_t,\qquad
 y_{t+1}=y_t-h(G^T G + m^2 I)x_t.
$$

Here $G$ is the signed side difference, $m$ the pin gain and $h$ the
step. Eliminate the displacement. With $y_{-1}=y_0=e_s$ at the source,

$$
 y_{t+1}=2y_t-y_{t-1}-K y_t,\qquad K=h^2(G^T G+m^2 I).
$$

The fit takes only the normalized rates, their order and the triangle
addresses. It receives no $h,G,m$, round metric, seconds or eigenmodes.
The [Arc apparatus](../../law.py) itself uses a round metric and pin.

## What makes the fit unique

At level $L$ put $n=2^L$. Count contacts from corner $i$ to each of
the twelve degree-five roots $r$. Use
$p_{ir}=\max(0,n-\operatorname{dist}(i,r))$ from the
[incidence labels](../../geometry.py). Group diagonal entries by
the sorted labels of $i$. Group directed entries $i,j$ on adjacent
corners by the sorted list of $(n+1)p_{ir}+p_{jr}$. The ordering in
this code distinguishes the two ends. Set all other entries to zero.

On seed $1801+L$ take the first $3n$ rates. For each diagonal class,
collect equations with target $2y_t-y_{t-1}-y_{t+1}$ at its corners.
The predictors are the current local rate and the sum of neighbouring
rates in each directed class. Each design $X$ has full column rank
at relative cutoff $10^{-10}$. This gives one least squares answer
within the stated class. If the measured inputs are
$X+\Delta X,z+\Delta z$ for a true pair $Xc=z$, the fitted answer
differs from $c$ by at most
$(\|\Delta z\|+\|\Delta X\|\|c\|)/\sigma_{\min}(X+\Delta X)$
when the perturbed design retains full column rank. This follows by
applying its pseudoinverse.

Use the same coefficients to propagate a unit launch through each stop
without intervening reports. The last column is the largest absolute
rate error per unit launch on the three other pairs at each level.

| Level | Rates per corner | Coefficients | Least singular value | Quiet sides | Lowest angle per write | Largest error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3 | 2 | 1.0623 | 10 | 0.246510 | 3.9 × 10⁻¹⁶ |
| 1 | 6 | 5 | 0.7039 | 20 | 0.123021 | 8.9 × 10⁻¹⁶ |
| 2 | 12 | 14 | 0.2794 | 40 | 0.061481 | 4.4 × 10⁻¹⁴ |
| 3 | 24 | 46 | 0.1281 | 80 | 0.030737 | 1.3 × 10⁻¹³ |
| 4 | 48 | 166 | 0.0847 | 160 | 0.015368 | 5.6 × 10⁻¹³ |

The independent directed fits differ from their transposes by at most
$8.2\times10^{-15}$ per entry. These are numerical checks. The other
pairs reuse the launch site and cancel the same kinds of disturbance.
They cannot distinguish unrestricted alternatives. On each quiet side
the two endpoints differ by less than $10^{-10}$ throughout the
calibration history. When they agree exactly, adding any multiple of
$(e_i-e_j)(e_i-e_j)^T$ leaves the entire response unchanged by induction.
The [second preparation](RANGING.md) separates one such alternative.

## A frequency with a size dependence

For an eigenvalue $\lambda$ of the symmetric part of the fit,
the recurrence gives $4\sin^2(\omega/2)=\lambda$ on the unaliased
branch. Use the positive lowest vector $w$. The least and greatest
ratios $(Kw)_i/w_i$ for the symmetric part bracket its lowest
eigenvalue in exact arithmetic. Indeed subtract that matrix from
a sufficiently large multiple of the identity and apply the positive
vector bounds to the resulting nonnegative matrix. The reported
floating point ratios and residuals carry no rounding guarantee.

Test $\lambda_0(L)=A\,4^{-L}+B$. Each adjacent pair gives
$B=(4\lambda_0(L+1)-\lambda_0(L))/3$. All four numerical intervals
contain zero with endpoints inside $\pm5\times10^{-15}$. The
installed conformal pin accounts for the decreasing scale. There is
no resolved additional constant in this scalar channel in active
write units. Neither a different channel nor a scale-dependent mass
is excluded. A physical rest energy needs a calibrated clock and the
identification of a stable released excitation.

## Replay

Use the [paired archives](FLIGHT.md#replay) and run from the root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.impulse" ROOT impulse.json
python -B -m "$p.units" ROOT units.json
~~~
