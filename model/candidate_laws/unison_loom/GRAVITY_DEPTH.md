# Does the detected Loom drive change the entropy of the field?

**2a · Observer measurements.** The eight central modes distinguish
the ordinary transfer from two ways of removing it. Their conditional
Gaussian report entropy stays exactly the same. In a quantum description
with a fixed covariance the displacement also preserves entanglement
across any fixed split into canonical subsystems. This closes off one
shortcut from the detected field to a gravitational source.

[Reports and controls](gravity_depth.json) · [Calculation](gravity_depth.py)
· [Checks](test_gravity_depth.py) · [What depth requires](DEPTH.md)

## Measuring the effect of the transfer

On the [eight unchanged Loom settlements](manifest.json), homes 0 and
79 or 319 compare origin records after delivery. Keep the first 24
active writes or the full history when shorter. Condition on the
opening differences and contact records. Withhold the electric
averages, loop reports and closing electric readings in the two
[angular bands](SURFACE.md). The comparisons are retrospective.

For each mode the [conditional forecast](QUANTUM_SURFACE.md) uses
\[
 g=kX+m,\qquad P'=P+J-hkg,\qquad X'=X+hP' .
\]
The recorded transfers give J. The calibrated nonlinear replay
supplies the additional drive m. Compare two distinct omissions.

* **Held drive.** Set J to zero in this oscillator while holding
  m at its original value. This isolates the explicit impulse
  in the representation. In particular m can retain information
  about the transfers.
* **Updated drive.** Remove the transfer from the [link
  update](reader.py) and recalculate the nonlinear force throughout
  the window, keeping the recorded load path and initial contrasts.
  This changes the future loop means. It violates the original
  link-to-load coupling and serves as a control.

Neither change was made during acquisition. Only the original
reports supply outcomes. The two controls share them.

| Panel | Reports | Held, log gain | Updated, log gain | Held, fitted coefficient ± SE | Updated, fitted coefficient ± SE |
|---|---:|---:|---:|---:|---:|
| L1 | 1,368 | 186.07 | 206.74 | 0.998 ± 0.052 | 0.955 ± 0.047 |
| L2 | 2,304 | 570.40 | 513.66 | 1.015 ± 0.030 | 1.019 ± 0.032 |
| L2 without L2-6093 | 1,728 | 404.79 | 406.77 | 1.051 ± 0.037 | 1.032 ± 0.036 |

The gains in nats compare Loom with the specified omission. For
each report i subtract the omission mean, divide by the calibrated
noise deviation and choose the sign so the predicted change \(d_i\)
is nonnegative. Call the result \(Z_i\). The means under the two
hypotheses are zero and \(d_i\). Conditional errors are independent
standard normals in the [surface projections](surface.py). The gain
is \(d^T Z-\|d\|^2/2\). Its conditional expectation under Loom
is the relative entropy \(D=\|d\|^2/2\), respectively 553.55
and 495.15 nats on L2. The coefficient \(d^TZ/\|d\|^2\) has
standard error \(1/\|d\|\). It measures position along the line
joining the two forecasts. In the held calculation this is the
multiplier of J. For the updated control that line need not follow
a nonlinear change in the coupling.

## Why a resolved signal can give zero first variation

Let the reference be the original law, and change the mean from
d to \(d+v\), keeping the same conditional covariance. The
reference negative log density is \(K(z)=\|z-d\|^2/2+\text{constant}\).
Gaussian integration gives
\[
 \Delta E[K]=\tfrac12\|v\|^2=D(p_{d+v}\Vert p_d),
 \qquad \Delta S=\Delta E[K]-D=0 .
\]
Thus even a large log gain can be entirely the relative entropy
remainder. This is the continuous Gaussian calculation corresponding
to the finite identity [cap_firstLaw_exact](../../../Lean/Thermodynamics/CapFirstLaw.lean).
It concerns differential entropy in fixed detector units.
Translation also preserves the entropy of any fixed linear
subcollection with a nonsingular noise covariance.

There is a quantum version of this obstruction. In the supplied
[driven Gaussian construction](quantum_surface.py), linear source
terms change first moments. At fixed design, number of writes and
probe couplings the covariance of the unconditioned quantum modes
does not depend on them. The same holds for the conditional covariance
after fixed Gaussian probes. States with the same covariance differ
by a Weyl displacement. In any fixed tensor split into canonical
mode pairs, the displacement factors across the split because the
two sets of operators commute. Each reduced density matrix changes
by unitary conjugation, leaving its spectrum unchanged. A finite
angular cutoff alone gives no such split into sharply localized
three-dimensional balls.

This argument also covers a recalculated deterministic m. It leaves
open changes of covariance, mixtures over unresolved transfers,
information in the comparison histories themselves, and different
detector algebras. A representation of the reports as a quantum
field does not identify its conditional entropy with the entropy of
a region. The [energy bookkeeping identity](../../../Lean/Thermodynamics/FirstLawIdentity.lean)
also leaves the physical energy and work calibration as inputs.

## A finite counterexample on the same reports

Read one bit per coordinate, \(Z_i-d_i>c\). At the original law
the chance of yes is \(\Phi(-c)\), where \(\Phi\) is the standard
normal cumulative distribution. For the held comparison with current
multiplier \(1+u\) it is \(\Phi(u d_i-c)\). Apply the finite
first law to the product of these bits at \(u=0\). With \(\phi\)
the normal density, the entropy slope is
\[
 \sum_i d_i\phi(c)\log\frac{\Phi(c)}{\Phi(-c)} .
\]

| L2 threshold c | Recorded yes | Loom mean ± SD | Held omission mean | Calculated slope, nats |
|---|---:|---:|---:|---:|
| −1 | 1,952 | 1,938.46 ± 17.54 | 1,564.61 | −470.75 |
| 0 | 1,147 | 1,152.00 ± 24.00 | 754.66 | 0 |
| +1 | 375 | 365.54 ± 17.54 | 192.22 | +470.75 |

These are three readers of one set of measurements. Even the zero
slope reader separates the two forecasts. The slopes are predictions
for hypothetical nearby means. The observations do not include an
experiment varying u. No sign of gravity follows from selecting a
bin boundary.

## 2b · A shorter test for a static round source

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
separates the calibration of a de Sitter reference (**prop:inside-sky**)
from the modular first law of a reconstructed field
(**lem:modular-first-law**). Here is a restricted test of the source
premise in **thm:source-ball**. It needs the same identified compact
source throughout, including its supports. Assume static spherical
symmetry and first variations about the calibrated background, with
length a and dimensionless area radius r. Put \(N_r=\sqrt{1-r^2}\).
Use a fixed regional reader and two different rims \(R<S<1\)
both enclosing the entire change.

If the modular law holds, the measured entropy derivatives satisfy
\[
 B_R=R s_R/(2\pi a)=E_N-N_R E,\qquad
 E_N=\int N_r\,\delta\rho\,dV,\quad E=\int\delta\rho\,dV .
\]
These are first variations on the background volume. Two rims
eliminate the unknown unweighted energy,
\[
 E_N=(N_R B_S-N_S B_R)/(N_R-N_S).
\]
One rim alone mixes the two moments. A third rim gives a held
prediction on the same line in N. Compare it with an independent
measurement of the weighted source. This could falsify the regional
reading before attempting to infer a force. The displaced conditional
Gaussian menu above gives zero for both moments if used as that reader.

For an actual gravitational prediction one also needs the fixed-volume
balances at the two rims and the static spatial response of
**thm:source-ball**, with the radial mass derivative supported
inside both rims. Multiplying the theorem's area loss by the rim
radius and eliminating the term proportional to N in the same way
gives the dimensionless exterior mass change
\(m_{\rm ext}=E_N/(4a\eta)\). To infer acceleration one needs a
separate lapse comparison. For example, if exterior clocks establish
that squared lapse is proportional to
\(F=1-r^2-2\epsilon m_{\rm ext}/r\) on the same calibrated spatial
metric, radial free fall from rest predicts
\[
 \delta\frac{d^2(ar)}{d\tau^2}=-\frac{m_{\rm ext}}{a r^2}
\]
at fixed release radius, in units with light speed one. This follows
from the radial geodesic equation \(-F'(r)/(2a)\). A lapse kept
at its reference value on the same changed spatial metric gives
a different reading. The paper's **thm:two-exterior-balances**
treats zero cosmological term. The de Sitter lapse just used here
is an additional hypothesis.

Loom supplies no such matched nested regions, independently weighed
static source or exterior free fall in this experiment. Its measured
change in forecasts establishes a field response. The transfer to
a gravitational source remains open. Loom is a candidate. The final
law remains open.

~~~sh
python -B -m model.candidate_laws.unison_loom.gravity_depth
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_gravity_depth.py
~~~
