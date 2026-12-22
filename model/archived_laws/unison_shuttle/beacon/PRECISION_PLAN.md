# How long do the conditional forecasts agree numerically?

## 1 · Fixed inputs

A late difference between the native decoder and the independent
calculation around write 561 on L3-1020040 was already known,
as was sensitivity on [earlier small spheres](../turn_test/README.md).
Use this same [completed survey](../transit/README.md) delivered to
home 0. The question concerns numerical reproducibility of the
conditional predictor. No new repair, intervention or alternative
observation is generated.

Use [drive.extract](drive.py) for the geometry, first offer
differences and signed gains through label 749. Reopen the same
pinned survey for the measured opening means and four real loop
channels at labels 1 to 750. Check exact overlap with the
measurements returned by drive.extract. Use origin labels, each
one active reference interval $\pi/(6\log 3)$ at its home.
No intervening field meter or simulator value feeds the forecast.

## 2a · Forecasts and numerical gaps

Use [drive.decoder](drive.py) to carry the measured gains in
order. Score each opening before that label's gains, and the
loop readings on the links entering that label. Score the final
loop without any later gains. Compare four forecasts.

* **Native** uses the recorded first differences and the
  original initialization, gradient and spectral exponential.
* **Independent** uses the same first differences and gains
  with the [second implementation](../../unison_loom/reader.py)
  of initialization, loop gradient and drift.
* **Spacing** uses native arithmetic with just the first
  difference on edge 964 (0 and 3) shifted one representable
  binary64 value away from zero.
* **Small** uses native arithmetic with that difference shifted
  by $10^{-12}$ away from zero.

Keep both perturbations even if arithmetic rounds one away.
They test input sensitivity at the address of the departure
study, leaving the actual transfer series unchanged. They are
numerical changes to the decoder, without an alternative physical
preparation. Run the native and independent decoders from the
first label without any subsequent reset.

For each instrument separately, compare each other forecast
$q$ with the native forecast $p$. For each label report
$g_t=\|p_t-q_t\|/\sqrt3$, in units of one standard error in
the direction of the difference for independent meter errors
of variance 3. Record first crossings above 0.1, 1 and 10,
for single labels and for prefixes $\sqrt{\sum_{i\le t}g_i^2}$.
The threshold 0.1 is the [departure study](BEACON_PLAN.md)
numerical agreement budget. Also report per-scalar RMS gaps
relative to one detector error in each window. These are
descriptive comparisons of predictions, with no detector
test at a selected crossing.

## 2a · Actual observations

Use separate consecutive 32-write windows through label 256,
then 257–320, 321–384, 385–448, 449–512, 513–560, 561–562,
563–750. For each of these 15 windows on each of two instruments,
record the following.

* For all four predictors test $\|y-p\|^2/3$ against a
  chi-square law with one degree of freedom per real scalar,
  using both tails.
* For each of the three comparisons set $d=(p-q)/\sqrt3$.
  Test both $\langle d,(y-p)/\sqrt3\rangle/\|d\|$ and
  $\langle d,(y-q)/\sqrt3\rangle/\|d\|$ against a two-sided
  standard normal. Skip zero directions.

The family has at most $15\times2\times(4+6)=300$ tests.
Use total error 0.01 divided by 300. Conditional on the first
and later opening contrasts, steering errors and measured
route, the opening mean and loop meter errors remain independent
under the ideal instrument. The reported error allocation is
for this retrospective comparison only. A small implementation
gap alone does not imply agreement with observations. Matching
the generator's arithmetic does not show stability to small
changes in the computation.

## 2b · Scope

This checks reproducibility of the prediction along one actual
trajectory. It cannot identify a physical flight time, establish
chaotic dynamics under exact arithmetic or set a universal
horizon for other histories and other conditional predictors.
