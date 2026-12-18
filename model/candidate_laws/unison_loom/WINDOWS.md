# Can the smooth electric readings set the optical clock?

**2a · Observer measurements.** No, for two specific identifications.
The electric signs persist too often for a direct reading of the
quiet current in the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
before **prop:cut-six**. After removing the driven response the
remaining readings are compatible with independent detector errors.
The correlations needed to [calibrate the clock](MODULAR_CLOCK.md)
are unresolved.

[Follow-up plan](WINDOWS_PLAN.md) · [Signs](windows.py) · [Counts](windows.json)
· [Subtract the forecast](residual.py) · [Four-reading blocks](residual.json)
· [Tests](test_windows.py)

## Which readings?

**1 · Preparation and 2b · agreement.** No change to Loom. Use the
four 320-home [settled histories](manifest.json). Receivers 0 and
319 agree on the active records after delivery. In each of the
[eight transverse coefficients](SURFACE.md) group successive
origin writes as 1–4, 5–8 and so on. First take the 24-write clock
panel. Also keep every complete block with a following opening.
The four histories then supply 41, 21, 16 and 10 blocks per
component. These are retrospective checks of existing measurements.

At step i call the closing c and the following opening average o.
They read the same central quantity with separate detector errors.
Compare c alone, the average of c and o, and half their difference.
The last choice cancels the common signal. This difference is
distinct from the contrast *within* an opening used for repair.

## A sign test that allows dependence through time

Suppose each component reads a fixed angular projection of the
quiet current in successive disjoint time windows with nonnegative
weights and positive gain. Include independent Gaussian errors.
Require a jointly centred Gaussian law with nonpositive
cross-covariance at **every** pair of separated times within
a component and zero covariance across components and runs.
The angular delta correlation and orthogonal angular functions
give the latter within one history under this hypothesis.
Orthonormality on the mesh alone cannot establish it.
Require these hypotheses conditional on availability of the
panel, or on the four lengths for the longer comparison.

For any j distinct blocks the chance that all their signs are
positive is at most \(16^{-j}\) by [Gaussian orthant comparison](SKY_CURRENT.md)
applied to all \(4j\) entries together. The same holds for
negative signs. Write B for the number of blocks and \(N_+,N_-\)
for the respective counts. For positive t, expand the product
\(\prod_b [1+(e^t-1)1_{\{b\text{ positive}\}}]\). The joint
bounds give
\[
 E\exp(tN_+)\le (1+(e^t-1)/16)^B .
\]
Use Cauchy–Schwarz on the two signs. The very same bound holds
for \(E\exp(t(N_++N_-)/2)\). At observed count a with
\(q=a/(2B)>1/16\), optimizing Markov's inequality gives
\[
 \Pr(N_++N_-\ge a)\le
 \exp\{-B[q\log(16q)+(1-q)\log(16(1-q)/15)]\}.
\]
Otherwise use one. The expected number of constant blocks is
at most B/8. There is no independence assumption across blocks
within a component.

| Panel | Instrument | All four agree | Upper bound | After flipping fourth |
|---|---|---:|---:|---:|
| First 24 | Closing | 50/192 | 0.00294 | 27 |
| First 24 | Average | 67/192 | \(6.61\times10^{-7}\) | 13 |
| First 24 | Difference | 26/192 | 0.958 | 24 |
| All complete | Closing | 183/704 | \(5.95\times10^{-10}\) | 93 |
| All complete | Average | 233/704 | \(2.67\times10^{-20}\) | 72 |
| All complete | Difference | 99/704 | 0.703 | 91 |

The two readings and two panels clear a four-test correction
at 5%. Omitting the longest history leaves 53/144 for the
first 24 paired readings, with bound \(4.54\times10^{-6}\).
The flipped counts are descriptive. They have no such guarantee.
The [initial four only](SKY_CURRENT.md) had little power here.

**Sensitivity to the stop.** Alternatively, suppose the proposed
quiet signals extend to arbitrary lengths with the above joint
law on each fixed prefix. A stopped rejection on a fixed prefix
requires that prefix to reject in the potential stream. To
allow even a data-dependent choice of four positive block lengths
\(b_i\), give each tuple weight \(\prod_i [b_i(b_i+1)]^{-1}\).
These weights sum to one by telescoping. Divide each bound by
its weight and cap at one. A union bound gives a valid test over
all such prefixes. For the full paired result the adjusted bound
is \(6.34\times10^{-10}\) or smaller. This argument assumes
an extendible quiet process. It makes no assertion about what
repairs would occur after a stop.

The test rules out the specified direct interpretation under its
assumptions, for *any* monotone time labelling that preserves
disjoint positive windows. It leaves overlapping windows, a
different angular covariance, a driven field and other detectors
open. It says nothing against a driven relativistic wave.

## What if we subtract the drive?

Use the first 24 writes and withhold c and o from the
[calibrated prediction](READER.md) of their mean p. Inputs
include the contact words and opening contrasts, the supplied
initial link rule, dynamics and meter calibration. Recompute
the answers independently through the [predicted loop traces](surface_forecast.py)
in a test on L2-7093. Neither calculation fits a gain on this panel.

With \(s=1/3\) form
\[
 Z_i=\sqrt{2s}((c_i+o_i)/2-p_i).
\]
In [the law](law.py) each opening adds two independent Gaussian
errors of variance \(2/s\). Their average and difference are
independent. Only the difference enters repair, so the stop does
not select the average errors. Each closing adds a fresh error
of variance \(1/s\). After the orthonormal projection the paired
standard deviation is \(1/\sqrt{2s}\). Conditional on the contrasts,
transactions and preparation, the ideal calibrated law therefore
gives independent standard normal errors in Z. This uses the
conditional mean calculation and the ideal draw model.

| Forecast | Constant blocks | Sum of squares on 768 readings | Upper tail for noise |
|---|---:|---:|---:|
| Full response | 24/192 | 827.73 | 0.0664 |
| Remove loop force | 61/192 | 1,574.76 | \(7.10\times10^{-58}\) or less |
| Half difference with zero mean | 26/192 | 769.66 | 0.476 |

For each pair of positions within the blocks, use the inner
product divided by 192. The six residual products in order
01, 02, 03, 12, 13, 23 are 0.0632, −0.0457, 0.0452, −0.1478,
0.0082, −0.0759. Under the noise law the two columns are
independent isotropic normal vectors. Their squared cosine
has the beta law with parameters \(1/2,191/2\) by rotating
one onto the first axis. The smallest two-sided probability
is 0.0748, above even the uncorrected 5% cutoff. Two of the
four needed products are positive. A ratio of these noisy
products cannot establish either proposed clock calibration.
These are angular components, with no measured monopole.

**Sensitivity.** For any extra signal shared by c and o,
condition on its realized vector v in paired noise units.
Suppose the calibrated prediction is otherwise exact and
the signal is independent of those errors given the design.
The sum of squares has a noncentral chi-square law with
768 degrees of freedom and noncentrality \(\|v\|^2\).
At the observed sum 827.73, setting the lower tail to 0.05
gives a one-sided 95% upper bound of **0.417 paired detector
standard deviations** on \(\|v\|/\sqrt{768}\), rounded up.
This is a bound on this panel's extra root mean square reading.
It allows a small common signal. It does not bound a signal
already in the forecast, a different detector calibration or
a population spectrum.

**Exact conditional limitation.** Under the ideal law with that
independent meter, a further independent current added to the
forecast would increase the conditional variance by its own
variance. Exact equality therefore gives zero additional
variance. Resets, conditioning on the driving reports and the
choice of meter matter here. A joint quantum description can
allocate fluctuations differently, as in the [two-band comparison](QUANTUM_SURFACE.md).
A different proposed clock must predict a comparison outside
this ambiguity. In particular a measured return from the
[same relay](EXPANSION.md) could constrain the optical
labelling without requiring a quiet electric residual.
