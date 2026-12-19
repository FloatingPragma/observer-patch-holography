# Can late observers measure a change in scale?

**Observers 0 and 319 receive a growing set of records. The same records
still allow steady, increasing and decreasing ratios between two candidate
clocks.** Over three equal ranges of local labels, Spindle limits the
last ratio divided by the first to 0.793–1.487 on the tested branch.
The conversion to a physical scale factor needs a stable relative
calibration and a measurement of what the field interval times.

[Measurements](comparison.json) · [Reader](read.py) · [Instrument tests](instruments.py)
· [Spatial checks](uniformity.py) · [Independent replay](test_drift.py)
· [Finite calibration argument](ClockDrift.lean)

**[Late signs from the owners](LATE_SIGNS.md).** A separate comparison
uses the local sign at sealing. On the new preparations it resolves
turns in all three windows without reconstructing the moving links.
The [paired repeat](comparison_fresh.json) narrows the allowed
Spindle ratio to 0.7718–1.2851. Its acceleration bounds still span zero.

## 2a · What the receivers get

Use the [eight paired settlements](../CLOCK_TRIAL.md) L2-106093 through
L2-113093 in steps of 1,000. Each has 320 homes. Both receivers verify
the seal, both copies of each contact and agreement on the entire active
record. During delivery each origin supplies one complete history.
Ten local delivery writes after its own last repair, home 0 has 139
origins and home 319 has 148. They reach 320 at 23 and 21 respectively.
A widening survey can happen with every separation fixed. These arrivals
alone supply neither repeated ranges nor a three-dimensional volume.

Read the records retrospectively. For each origin group its labels
1–10, 11–20 and 21–30, and use opening 31 for the last electric
comparison. All eight histories reach that label. Earlier records in a
late inbox are accessible observations. No simultaneous first event
or date before the receiver existed enters the analysis. Pooling tests
the hypothesis of a common response at the specified local labels.
It does not synchronize clocks.

## 1 · Two independent kinds of reading

**Electric response.** Use the [Loom balance](../../unison_loom/BALANCE.md)
on the shared electric records. The two laws give identical transactions
and electric readings. Count them once. Use the gaining lower home's
signed change \(f_i\), the mean opening \(o_i\), closing \(c_i\) and
loop combination \(z_i=(2\,\Im\mathrm{tr}_3-3\,\Im\mathrm{tr}_2)/5\).
Let \(C\) be the oriented ring incidence with columns multiplied by
six over ring length. Set \(m_0=0\) by preparation and
\(m_i=(c_i+o_{i+1})/2\). Form

\[
 X_i=f_i+m_{i-1}-m_i,\qquad Y_i=Cz_i .
\]

Ask whether the mean of \(X\) equals \(b\) times the mean of \(Y\)
on each window. The kick coefficient \(b\) is free in each test.
No trajectory of links enters this part. Under the native equal-variance
Gaussian calibration, condition on the opening contrasts and transactions.
The errors of \(m_i\) have variance 1.5, independent of the loop errors.
Thus the temporal covariance of \(X\) is tridiagonal \(K\) with diagonal
3 and adjacent entries −1.5. At the preparation the first diagonal
is 1.5. The spatial covariance of \(Y\) is \(G=3(13/25)CC^\top\).
Adjacent windows share a measurement.

For arrays with time down the rows and contacts across the columns take

\[
 R=bY-X,\qquad W=(K+I)^{-2}(K Y+bXG).
\]

The cross covariance vanishes since the two terms are opposite copies
of \(bK\otimes G\) before smoothing. Joint Gaussian errors give independence.
The fixed smoothing changes power only. Conditional on \(W\), the sum
of \(\langle W,R\rangle\) across runs is centred normal with variance
the sum of
\(\langle W,KW\rangle+b^2\langle W,WG\rangle\).
Invert its two-sided test at 0.001 by finding every positive endpoint
of the squared quartic inequality. The calculation checks root separation
and substitution and pads the surviving endpoints by \(10^{-8}\).
[Tests](test_drift.py) rebuild the statistic from upper homes and a
direct error calculation, and reverse the loop quadratures.

**Hand turn.** Keep every sign whose entire interval since reset or
preparation fits in a window. The resulting 11,513 signs per law
divide as 6,654, 2,773 and 2,086. Use the [transport reader](../clock.py)
with the trigger mask and measured contrasts before scoring the sign.
The profile tests a common free angle \(\theta\) per turn, independently
in each window. Spindle has the supplied second frequency
\(\rho=(3+\sqrt5)/2\). Loom has one relative frequency.
Moving hands require the calibrated link reconstruction, including
its fixed drift and kick. We vary the measured response coefficient
in the field test separately. These comparisons do not constitute a
joint family of changed microscopic laws.

Under a proposed angle the likelihood ratio of the reference
\(\pi/6\) to that angle has conditional expectation at most one.
Use the calibrated independent sign draws and keep angles with ratio
at most 1,000. Cover \([0,2\pi]\) by bisection. A hand of age \(n\)
has spectral width at most \(D=n\rho\) across the product of free
turns, with \(\rho=1\) for Loom. Centre each generator by a scalar.
The first and second derivatives of the unitary product then have
norms at most \(D/2,D^2/4\) by the product rule. For either outcome
projector \(P\), write \(p=(1+\langle\psi,(2P-I)\psi\rangle)/2\).
The reflection has norm one, so \(|p''|\le\|\psi''\|+\|\psi'\|^2
\le D^2/2\). For a cell of half-width \(h\) use the midpoint
probability plus \(D^2h^2/4\)
as the constant term of its affine upper bound. Apply a logarithm
tangent there and maximize the sum of the tangents at one common
endpoint. Retain all unresolved cells. Numerical padding covers
roundoff heuristically. The outer cover has resolution \(2\pi/65536\).
Extra turns remain a separate question.

## 2b · What changes with the label?

| Origin labels | Electric kick | Spindle radians | Loom radians | Spindle radians per kick |
|---|---:|---:|---:|---:|
| 1–10 | 0.320–0.373 | 0.498–0.541 | 0.475–0.554 | 1.337–1.687 |
| 11–20 | 0.326–0.393 | 0.477–0.554 | 0.433–0.571 | 1.216–1.695 |
| 21–30 | 0.295–0.366 | 0.488–0.588 | 0.440–0.604 | 1.337–1.989 |

Use the [unrounded bounds](comparison.json) for division. All three
windows retain the nominal pair \((\pi/6,1/3)\). The last to first
ratio on Loom is 0.699–1.600. Let \(s_i=\theta_i/b_i\). Assign each
window a hand length \(10\theta_i\) in radians. Between consecutive
window centres the increment is \(d_i=5(\theta_i+\theta_{i+1})\).
The Spindle slopes \((s_{i+1}-s_i)/d_i\) lie in [−0.097, 0.074]
and [−0.075, 0.160]. Twice their difference over \(d_1+d_2\) lies
in [−0.031, 0.053]. These are outer bounds on finite differences
of an instrument ratio. They give no resolved sign of acceleration.

**Remove transport.** Only 263, 22 and 27 signs respectively stay
at home throughout their intervals. Every exchange triggers a reset.
A direct replay of these local pulse sequences needs no link transport.
The last two samples retain zero free turn on both laws, with several
disconnected allowed ranges. The quoted precision requires the moving
hands. A stationary clock with repeated late readouts would test this
dependence.

**Location and direction.** At \(b=1/3\), use the first three
nonconstant [modes of the wiring](../../unison_loom/carrier.py)
as a survey. Normalize the two endpoint vectors of each dual edge.
Take their normalized sum for position and normalized difference
for its axis. Multiply the guide by the three position components
and five independent traceless quadratic functions of the axis.
Project the residual on these eight guides and the original guide.
Use the same conditional covariance formula by polarization and
subtract the scalar projection in that covariance. The three joint
chi-squares on eight degrees of freedom are 13.12, 12.10 and 10.99.
The separate position and direction tests also have tail areas above
0.068. The test is invariant under a common rotation of the survey.
It would detect some systematic detector differences. It cannot certify
spatial homogeneity or isotropy of the physical universe.

These are retrospective comparisons. The nominal union bound for the
three field intervals, twelve hand covers including the stationary
controls and nine spatial diagnostics at 0.001 each is 0.024 under
their calibrations. It does not account for choosing this analysis
after seeing earlier studies of the runs.

## What would turn a ratio into a physical reading?

Suppose a local standard advances \(\theta=\nu T\) in proper duration
\(T\), and a field meter reads \(b=\gamma\int d\tau/a(\tau)\)
over the same interval. Then the harmonic mean scale \(A\) satisfies
\(b A=(\gamma/\nu)\theta\). With one relative gain the measured
ratio determines relative scales, with no exponential law. If the
gain can change, **any** positive scale series works by choosing
\(g_i=b_i A_i/\theta_i\). The [Lean proof](ClockDrift.lean) checks
these finite identities for positive rational readings. It also checks
how reversing a ramp or redistributing three subintervals can preserve
an integral. The statistical and physical assumptions remain separate.

A discriminating measurement would repeat a timed return to the same
source with a calibrated turnaround, compare its frequency against a
local clock and hold out another bearing and receiver. A model of the
microwave sky must predict angular correlations and polarization that a
late receiver can measure. No sky-temperature calibration or map from
these three survey modes to acoustic peaks has been established here.
The [de Sitter conversion test](../CLOCK_TRIAL.md) retains its own
assumptions. Neither that test nor this one identifies an electron.

## Reproduce

Run from the repository root with its pinned Python dependencies.

~~~sh
p=model.candidate_laws.unison_spindle.clock_drift
python -B -m "$p.read" comparison.json
python -B -m pytest -q model/candidate_laws/unison_spindle/clock_drift
lean model/candidate_laws/unison_spindle/clock_drift/ClockDrift.lean
~~~

Both [Spindle](../clock_replica/manifest.json) and
[Loom](../../unison_loom/clock_replica/manifest.json) manifest SHA-256
digests appear in the [output](comparison.json).
