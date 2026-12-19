# A response beyond a scalar phase on Thread

**A single reversed boundary transfer changes both loop magnitudes away from the
two corners it hits directly.** On eight held starts the projection of the
measured response clears the largest prediction of the phase-only model by
10.10 conditional standard deviations. Uniform changes of cap polarity give
no response on this interval. The distinction matters for gravity. The
surface interaction already predicts the signal, and the polarity contrast
that changes the [electrical dipole](../caps/README.md) remains invisible
to these loop meters while later gains match.

[Retrospective plan](PLAN.md) · [Reader](read.py) · [All starts and checks](results.json)
· [Settled archives](../caps/records/manifest.json) · [Original protocol](../caps/PLAN.md)

## 1 · Source and controls

The [60 complete level 1 repairs](../caps/REPLAY.md) have five arms per
start. At each of two opposite caps around vertices 4 and 7, five doubles
meet five vacancies. The sign p means an inside gain and m an inside loss.
The pure settings are pp, pm, mp and mm. The flip setting reverses one
transfer of pp at cap 7. Eight starts condition the remaining loads and
offers to hold one extra double and one vacancy apart for 20 writes.
Four starts have ordinary remaining loads and offers. We kept all starts
and used no new arms.

The [delivery check](../caps/read.py) verifies the archive hashes, journal
commitments and both receipts. Receivers 0 and 79 agree on every active
measurement. They give one observation per coordinate. Each origin
has the reference calibration $\pi/(6\log 3)$ per active write. We match
by numbered origin writes in this protocol, with no elapsed path time
inferred from the match.

For each corner we read the real and imaginary parts of the three- and
two-dimensional block traces of its oriented loop. At each write
[the apparatus](../../unison_shuttle/law.py) adds independent normal
errors with variance 3 per real coordinate. These errors do not select
later gains, contacts or consent. Runs of a start share their errors.

Both forecasts start with the delivered opening differences and take
gains from the ordered words of contact. They never use measured
loop answers, hand answers, private seeds or simulator states.
[One](../../unison_loom/connection.py) uses the lower endpoint changes
and eigenvalue exponentials. [The other](../../unison_loom/reader.py)
uses negated upper endpoint changes, prefix and suffix products and
Taylor exponentials. Their largest disagreement is below
$6.3\times10^{-12}$. The largest difference between the observed
and predicted paired displacements is below $1.4\times10^{-15}$
on the common intervals. This checks the coupling of the errors.
It does not give a single meter such precision.

We stop at 20, earlier consent, or the first subsequent write with
different gains in the pair, whichever comes first. Its loop reading
precedes that write's kick.

* A pure change adds the edge gradient of a cap indicator times a
  scalar in each block. Its circulation vanishes. The link phases
  commute with each block and cancel around every loop. The loop
  force is unchanged, so the difference remains a gradient while
  later gains match. The largest complex disagreement across the
  pure arms against pp is below $4.3\times10^{-12}$.
* At write 2 the reversed edge gives nonzero circulation only at
  corners 14 and 18. With signed circulation $c$ in each loop's own
  traversal, $|c|=2$, the trace factors are $e^{ic/9}$ and
  $e^{-ic/6}$. The maximum complex change is 0.6563. The maximum
  change of a predicted magnitude is below $1.8\times10^{-15}$.
* A rotated loop can change the traceless block force on its edges.
  At each further update only adjacent loops can be newly affected
  through those edges. At corner distance $d$ from the hit pair,
  no complex change precedes write $2+d$. The six shells contain
  2, 8, 11, 12, 8 and 1 corners. Both receipts and forecasts agree
  exactly before this bound. This is a support check on the surface.

## 2a · Can arbitrary scalar rotations explain the readings?

Use writes 3 through the cutoff on the 40 other corners. Write $a,b$
for the pp and flip forecasts, $U,V$ for their measurements. Each
index combines a start, write, corner and block. The **flip reading
alone** enters the first two scores, with the matched pp forecast
as a supplied reference. The forecasts are conditional on the recorded
contacts. We looked at held pairs when designing the analysis, so
these are retrospective contrasts in units of detector error.

| Sample | Complex readings | Disk score | Expected under Thread | Same disk test on pp | Squared magnitude | Paired | Paired removing static offsets |
|---|---:|---:|---:|---:|---:|---:|---:|
| Held triplet | 5,760 | 7.30 | 7.03 | −0.69 | 6.95 | 54.87 | 21.89 |
| Held doublet | 5,760 | 6.98 | 7.09 | −1.27 | 5.44 | 35.22 | 19.94 |
| Held both | 11,520 | 10.10 | 9.98 | −1.39 | 8.56 | 65.21 | 29.60 |
| Free both | 1,600 | 2.21 | 2.16 | −0.53 | 2.11 | 18.77 | 9.91 |

The free pp and flip windows end at writes 2, 6, 16 and 4 in order
of seed 1581101 through 1581104. The first gives no eligible readings.
The fourth leaves no contrast after removing offsets. All three
nonempty disk scores are positive. The eight held disk scores range
from 1.98 to 7.08. The different columns reuse measurements.

**Disk.** Allow an independent phase at every index and even allow
attenuation. Then each flip mean $m$ lies in $|m|\le |a|$.
Let $g=(|b|-|a|)_+$ and $w=g b/|b|$ with zero at $b=0$. The statistic

$$
Z=\frac{\Re\sum \bar w V-\sum g |a|}{\sqrt{3\sum g^2}}
$$

has conditional unit variance and mean at most zero under that
hypothesis. At the predicted means $b$ it has expectation
$\sqrt{\sum g^2/3}$. The measured held score differs from this
expectation by 0.12. This tests a specific projection. A negative
pp reference score is allowed since its phases need not maximize
the projection.

**Squared magnitude.** For $q=|b|^2-|a|^2$ use
$\sum q(|V|^2-6-|a|^2)$ divided by
$\sqrt{\sum q^2(36+12|a|^2)}$. Subtracting 6 removes the two
quadrature variances. For unchanged magnitudes the mean is zero
and the denominator is the exact conditional standard deviation.
The statistic need not be Gaussian.

**Paired comparison.** This stronger laboratory test uses both
settlements. No observer receives both on one run. Assume
$U=\alpha+\xi$ and $V=\beta+\xi$ with shared errors.
Then $D=V-U$ gives the displacement without the common error.
For $s=D/|D|$, the comparison

$$
 X=\Re[\bar s(V+U)]=\frac{|V|^2-|U|^2}{|D|}
$$

has variance 12 and zero mean under $|\alpha|=|\beta|$ for
any common magnitude. The prediction sets the signed weights
$h=q/|b-a|$. Omit displacements below $10^{-6}$ in either observed
or predicted magnitude of the difference, leaving 10,512 held
coordinates. Report $\sum h X/\sqrt{12\sum h^2}$. A common complex
offset fixed over writes adds a linear combination of $\Re s$ and
$\Im s$ to $X$. Projecting $h$ off these two columns separately
per start, corner and block removes it. This uses the measured
directions only in the paired test and relies on common errors.
Time-dependent offsets and unmatched errors would require other
controls.

## 2b · What the agreement says about area

This gives two separately read internal responses to a source with
circulation. Neither supplies a measured transverse length. The
[spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
requires calibrated directions, ordered current covariances, angular
weights and delay matching for `thm:sky-maxwell`. Its `prop:ruler`
requires a directional sign family and a Fisher-to-length calibration.
The fixed-volume argument in `thm:record-stationarity` needs a saturated
register. These measurements do not establish those hypotheses.
The [equal-volume ambiguity](../optical_order/AREA.md) also preserves
specified exterior optical and Maxwell comparisons while changing
the interior area. A discriminating test would require an independent
ruler at the sampled rim and a prediction for the same source.
The present contrast does not identify a physical area, a light speed,
gravity or a third spatial dimension.

## Replay from the repository root

```sh
python -m model.candidate_laws.unison_thread.shape.read | cmp - model/candidate_laws/unison_thread/shape/results.json
python -m pytest -q model/candidate_laws/unison_thread/shape
```

The byte comparison is for matching numerical libraries. The regression
test allows roundoff and checks the forecasts again with all measured
loop answers masked.
