# Can the interaction itself time the optical clock?

**2a · Two measurements remove one calibration.** A transfer
and a loop report predict an electric change. The resulting
electric circulation predicts a rotation of the next loop's
trace. If one common gauge factor weights both terms of
[Loom's action](ACTION.md), the product of these two response
coefficients is the squared time step. The factor may change at
every write. The exact conditional law fixes both coefficients
on 412 consecutive intervals across eight settlements.

**2b · Physical interpretation.** Suppose each active origin
write spans one common proper period and the gauge step measures
a fixed comoving unit of conformal time. Then the exact Loom
reading has zero expansion on these intervals. The finite
records disfavor rapid expansion under specified calibrations.
A slower change is detectable only in a much more restrictive
comparison below. Identifying the field step with a physical
light clock remains open.

[Plan and follow-ups](PRODUCT_PLAN.md) · [Derivation and statistical method](PRODUCT_CLOCK.md)
· [Finite algebra](ProductClock.lean) · [Measurement bounds](product_clock.json)
· [Predictions](product_replay.json) · [Checks](test_product_clock.py)

## See what home 0 recorded

From the repository root run

~~~sh
python -B -m model.candidate_laws.unison_loom.product_view loom-product.html
~~~

Open the file locally. The [viewer](product_view.py) displays
the two receiving homes' *own* instruments. Play the record
through write 24 and then to the available end of the test.
Try changing only the precision of the opening settings.
[Display source](product_template.html)

For example, on L2-7093, home 0 at write 60 records **1.3931**
on seam 1 at closing. The fixed-step mean is 0.4111. The trial
log growth of 0.0001 gives 0.3859. This single report cannot
distinguish them at detector standard deviation \(\sqrt3\).
The 18 local readings per write together give the following
log likelihood gains in nats for the fixed step.

| Home 0 | Through 24 | Through 60 or settlement |
|---|---:|---:|
| L2-6093 | 0.074 | 21.353 |
| L2-7093 | −0.226 | 9.622 |
| L2-8093 | 0.104 | 37.676 |
| L2-9093 | −0.156 | 1.050 |

The four histories are separate experiments. No single home
has the pooled evidence during one settlement. The sign of a
gain identifies the better of two conditional forecasts. A
future local detector could change that comparison.

**1 · Preparation and timing.** Reuse the [complete recorded
settlements](manifest.json). No change to repair, simulated
alternative data or new preparation. Both receivers, 0 and 79
or 319, verify the same active commitments. Each home counts
its own writes of three appointments. Receipt and seal come
later. The predictors use shared information from the deliveries.
On L2-7093 home 0 seals at local version 111. It can then
check the earlier conditional predictions. A prediction of
a withheld instrument value is distinct from an online forecast
before the transfer settings arrive.

## What would an expanding reading predict?

In the [paired-clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
of the spacetime paper, the expanding branch has remaining
optical time proportional to \(\exp(-\tau/\ell)\). With a
constant proper period T and \(g=T/\ell\), the optical interval
therefore shrinks by the factor \(e^{-g}\) from one period to the
next. The [hand calibration](MODULAR_CLOCK.md) gives 0.47819
modular units per active write on the specified reference. If
that parameter equals the limiting current's modular parameter,
the implied g is 3.00455. This uses constant increments through
resets and the branch without additional turns.

Test a fixed comoving mesh with the same charge, detector and
spatial calibration on each visit. Write b for the measured
impulse coefficient and d for the turn coefficient. With one
action weight m, \(b=mh\) and \(d=h/m\). The optical
identification would imply
\[
 \frac{b_{i+1}d_{i+1}}{b_i d_i}=\exp(-2g).
\]
Loom has \(b=d=1/3\). The [identifiability calculation](PRODUCT_CLOCK.md)
shows that equality of the full conditional measurement laws
forces these same values almost surely given the eight transfer
ledgers in the ideal continuous model. It uses the nonzero
force and two independent responses of the circulation on
each interval. Thus varying m cannot give a second exact
expanding reading **under the assumed clock correspondence**.
This conclusion needs no identification of individual particles.
Giving the kinetic and potential terms independent weights
removes the implication.

## What do noisy measurements decide?

### Allow a different coupling at every age

Give b and d unknown values at each active age, common across
the four histories at a given level. Allow any initial scale,
\(b>0\) and \(0<d\le1\). Use all intervals with a following
reading through write 80 or settlement, 266 intervals on L2.
The [calculation](product_clock.py) uses the actual reported
impulses and rotations. Conditional predictions from opening
contrasts and transfers supply weights only. The test remains
valid for arbitrary real heights of the two-level trace and
does not require those predictions to be exact. It assumes
the [native Gaussian imprecision](BALANCE.md) and the two
response identities.

The table gives lower bounds on a log score that must exceed
**6.462** for exclusion with the stated allowance for explored
tests. At the true sequence the unlogged score has mean one.
The procedure tests *all* histories with the optical step
shrinking by at least the indicated log amount each time.
A low bound is inconclusive. The trial is growth by 11/9
every 13 proper periods, \(g=0.0154362\).

| Choice | Trial | Direct hand conversion |
|---|---:|---:|
| L2 through 80 | 8.744 | 44.476 |
| Finer product bins | 8.790 | 44.476 |
| Independent calculation of filters | 8.744 | 44.476 |
| Through 60 | 6.301 | 40.145 |
| Through 24 | 1.011 | 19.203 |
| Omit L2-6093 | 2.981 | 28.181 |
| Different b and d paths per history | −5.289 | 24.777 |
| Closing alone for the turn | 3.034 | 44.026 |
| Next opening alone for the turn | −1.418 | 43.829 |
| Meter-only filters | −9.472 | −8.828 |
| Extend d through 2 | −9.041 | 0.143 |
| L1 joint | −2.929 | 1.421 |

**The trial exclusion depends on the longer records and common
calibration.** On the main L2 comparison, the retained constant
rates lie inside [−0.01270, 0.01514] per period. This outer
bound includes zero and 0.0001. Extending d through two loses
even the exclusion of direct conversion in this procedure.
The exact irrationality argument does not guarantee enough
precision to resolve windings in one noisy history.

### Keep the full response and initial settings fixed

The [second calculation](product_replay.py) uses stronger
hypotheses. Predict all electric opening averages, closings and
four loop quadratures using the first measured contrast on
each contact, the gains and the complete calibrated Loom
response. The calculation reconstructs the links from these
inputs. No sign values, measured electric averages, closings,
loop outcomes or simulator matrices enter. Each prediction
uses only transfers up to that write. Earlier instrument errors
cannot drive later settings in the specified law.

For interval i starting at zero, try
\[
 b_i=\tfrac13 e^{-(1+s)g(i-j)},\qquad
 d_i=\tfrac13 e^{-(1-s)g(i-j)} .
\]
Use s = 0 and \(j=0\) as the first comparison. Move the change
entirely to one coefficient with \(s=\pm1\), or fix both
coefficients at the centre of the first 24 intervals with
\(s=0,\ j=11.5\). These are point hypotheses with the same
measured settings. The set includes both signs of the rate.
Repeat with a fixed clock and only a constant calibration
offset, or rounding of the first contrasts.

Let \(\mu\) be the reference prediction, \(\Delta\) the
alternative minus the reference and y the actual reports.
With \(D=\|\Delta\|/\sqrt3\), the statistic
\[
 Z=D-\frac{\Delta\cdot(y-\mu)}{3D}
\]
is standard normal under that alternative. The gain in
log likelihood of the reference is \(DZ-D^2/2\).
Use the one-sided threshold 2.94 for the 30 alternatives
on the pooled L2 comparison (Bonferroni at 5%). The other
columns are overlapping checks. Here are selected scores.

| Clock or control | L2 through 24 | L2 later | L2 all | L2 home 0 only |
|---|---:|---:|---:|---:|
| g = 0.0001 | 1.99 | 111.49 | 111.50 | 11.83 |
| g = −0.0001 | 1.24 | 112.64 | 112.65 | 11.80 |
| g = 0.000001 | 0.40 | 25.56 | 25.56 | 3.85 |
| g = −0.000001 | −0.37 | 19.49 | 19.49 | 2.13 |
| g = 0.00000001 | 0.38 | 1.77 | 1.77 | 1.25 |
| Fixed log offset 0.0001 | −1.49 | 93.52 | 93.51 | 10.78 |
| Round to 16 fractional bits | 0.52 | 51.55 | 51.55 | 4.18 |
| Round to 24 fractional bits | 0.41 | 1.36 | 1.36 | 1.78 |

For both signs of 0.0001 every one of the four prescriptions
gives pooled Z above 111. Removing the longest history still
gives Z above 97. For both signs of 0.000001 all four give
pooled Z above 19. The 0.00000001 comparisons disagree across
calibrations. L1 does not resolve the first growth comparison.
This finite list gives no continuous confidence interval.
The rounding and offset controls show how much the late
prediction relies on the stipulated calibration.

**Reference check.** The full L2 residual is 361,602.67 on
360,192 numbers, upper tail **0.0484**. Through 24 and later
separately the tails are 0.0852 and 0.156. For home 0's 4,032
numbers the tail is 0.133. L1 gives 0.713. Retain the excess
scatter alongside the [gradient discrepancy](MAXWELL.md#step-1--predict-a-second-instrument).
The small tails deserve independent calibration. Two
implementations, using respectively ring derivatives with a
Taylor exponential and cyclic transport with a Hermitian
eigensystem, agree to within \(3.9\times10^{-7}\) per component
through the tested horizon. This is a numerical cross-check.
Tiny or underflowed Gaussian tails in the [scores](product_replay.json)
are conditional diagnostics.

## Why the Maxwell maps can still agree

The [Maxwell replay](MAXWELL_WINDOWS.md) keeps the incoming
radiation drive fixed and changes how the receiver assigns
optical times to it. Its two charts are nearly indistinguishable.
Here the alternative clock changes the gauge action that
**generates** the drive. That identification is an extra
premise. On Loom, imposing it makes the direct expanding
interpretation substantially harder to sustain.

A decisive next comparison would time a matched light signal
against a second running standard and check whether its
change of duration follows the measured product. A fixed
proper mesh in place of a fixed comoving mesh, motion of the
endpoints, a different current clock and a distributed
interpretation of the apertures remain possible. These
measurements establish no gravitational focusing or particle
spectrum.

## Reproduce the checks

~~~sh
python -B -m model.candidate_laws.unison_loom.product_rank
python -B -m model.candidate_laws.unison_loom.product_clock
python -B -m model.candidate_laws.unison_loom.product_replay
python -B -m pytest -q model/candidate_laws/unison_loom/test_product_clock.py
~~~
