# A gravity comparison from six sky readings

**On nine of fourteen ordinary settled histories, observer 8 resolves
a nonzero signal in six angular averages.** The averages have a
conditional 3+1D Maxwell description. In that description the same
signal puts a lower bound on [how much light should focus](BEAM.md)
under a specified null response. The bound allows other radiation
that the six measurements miss. The physical response remains to
be established.

[Forecast and measurements](sky_flux.json) · [Reader](sky_flux.py) ·
[Finite bounds](LatchFlux.lean) · [Quantum interpretation](VACUUM.md) ·
[Other interpretations](REGIONS.md)

## 1 · The experiments behind the test

Use the unchanged [Latch law](../../law.py). The [first](../windows/held.json.gz)
and [second](fresh.json.gz) groups have 80 homes. In the
[larger archive](../refinement/holdout.json.gz) keep the two
ordinary 320-home controls. The original acquisitions use the
Collider through agreement, alternate service, audit and delivery
to every home. The loaders check their pinned files and deliveries.
The report lists the three receipt hashes. This analysis reuses
existing histories. Only the unshifted preparations enter.

In each history receiver 8 can compare reports after delivery.
Use the active opening at each home of origin, matched by write
number, with one write of the local hand as clock unit. Its
declared free interval is $\pi/(6\ln3)$. Sharing the active index
supplies an ordering of the comparisons. A common physical cadence
is an additional hypothesis. No receiver uses data from another
sphere to predict an opening.

## 2a · One real number per contact suffices

Withhold both offers at the next opening. To forecast their mean
on one seam, retain a scalar $m$, initially zero. At a completed
appointment read the lower and higher offers $l,h$, signed gain
$f$ from the word at the lower address and close $c$. Put
$x=(l+h)/2-m$ and $d=(l-h)/2$. Then update

$$
 m_{\rm next}=c-x\sqrt{1+\frac{1-f^2+2(|m|-mf)}{x^2+d^2}}.
$$

This subtracts the [outgoing powered ray](../../../unison_clasp/law.py#L26).
The remainder is exactly the central component entering the next
write. It uses no fitted parameter, loop report or hidden link.
Together with [inversion in the other direction](TRANSFER.md),
this shows how much of the inferred field is redundant on the
agreed journal. The scalar alone need not suffice for the full
repair, transport or later hand probabilities.

Use the two orthonormal triplets of the [Loom sky instrument](../../../unison_loom/MAXWELL.md#step-1--predict-a-second-instrument)
on the received triangles. The first comes from home gradients,
the other from oriented circulations. The geometric alignment,
including handedness, is fixed without reading the targets.
Call the six projected means $m_j=(p_j,b_j)$ and the corresponding
actual projected opening averages $Y_j$. Each prediction uses
only earlier records. Count each seam once. The final close can
be checked for consistency, but has no further active opening.

A second prediction uses only loads. If $D$ adds incident gains
with their local signs, the loop term vanishes under $D$. For
the first three normalized nonconstant home modes $U$ with
eigenvalues $k^2$ of $DD^t$, the gradient prediction is

$$
 p_j=(q_{j-1}-q_0)^t U/k,
$$

where $q_0$ lists initial loads and $q_{j-1}$ lists loads after
the preceding write. Division is by column. The largest error
in the unprojected divergence across all cuts is below
$6.50\times10^{-10}$.

A separate circulation check uses the two imaginary loop channels.
Subtract the gain from the inferred change of central component.
It should equal the oriented loop kick based on
$(2\,{\rm Im}_3-3\,{\rm Im}_2)/5$ with step $1/3$ and the
[corner normalization](../../../unison_loom/BALANCE.md).
The three projected differences have squared length 786.57
in 780 whitened scalar readings. The six opening residuals have
squared length 1,511.36 in 1,560 readings. These totals check
scale. The sequential comparison below accounts for stopping.

## A test that allows feedback

The [actual priority](../../../unison_reply/law.py#L28) is decided
before the fresh pair of errors. Conditional on the past each
new opening average has variance 3. Orthogonal projection gives
the same variance per component and independent Gaussian errors
under the ideal instrument. Closing errors need not be Gaussian,
and the next priority can depend on previous meter errors. Avoid
conditioning on the final history or on how long it lasted.

Let $\mu_j$ be the true conditional mean. Use either predictable
template $h_j$, the three load predictions or the six predictions
above, with $Y_j$ in the corresponding components. Sum through
each available prefix. Write $P=\sum |h_j|^2$ and $S=\sum h_j\cdot Y_j$.
Then

$$
 \exp\left[(S-\sum h_j\cdot\mu_j-P/2)/3\right]
$$

has initial value one and conditional mean multiplier one.
The probability it ever crosses $1/\alpha$ is at most $\alpha$
by stopping at the first crossing and then increasing the horizon.
At consent freeze the process. A tied offer has probability zero
under the ideal law. On a failure to decode a past reading take
subsequent templates zero for this argument. No such failure
occurred. By [Cauchy–Schwarz](LatchFlux.lean), simultaneously in time,

$$
 \sum|\mu_j|^2\ \ge\
 \frac{[S-P/2-3\log(1/\alpha)]_+^2}{P},
$$

using zero when $P=0$. The right side tests actual outcomes even
if the template is inaccurate. Take the largest prefix bound as
a bound for the total. Use $\alpha=0.01/28$ for fourteen histories
and two templates. This is the error allowance for that fixed
menu under the ideal draws. The analysis is retrospective and
the histories have been studied before. The allowance covers
neither arbitrary choices of detector nor previous searches.

## What each observer can resolve

Opening numbers below omit the common prefix 202612. The two
log ratios are $(S-P/2)/3$ at the stop, against zero conditional
mean. The threshold is 7.9374. The next column is the six-component
lower bound from the observations. The last two columns instead
use the complete calibrated prediction $P=\sum|m_j|^2$. They are
the [conditional area bounds](BEAM.md) $P/3$ and $7P/10$ in
units of $gCa^2$, summed over that one history. They do not
measure areas. Values are rounded.

| Start | Writes | Load log ratio | Six log ratio | Signal lower bound | Fixed volume | Past cone |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 919 | 37 | 53.142 | 63.944 | 73.441 | 128.135 | 269.083 |
| 920 | 10 | 3.991 | 7.304 | 0.000 | 15.227 | 31.978 |
| 921 | 8 | 2.421 | 12.139 | 4.270 | 12.402 | 26.045 |
| 922 | 5 | 0.388 | 1.454 | 0.000 | 2.279 | 4.787 |
| 923 | 4 | 0.417 | 1.533 | 0.000 | 2.242 | 4.709 |
| 924 | 11 | 5.964 | 11.396 | 2.704 | 14.466 | 30.378 |
| 925 | 9 | 2.046 | 6.213 | 0.000 | 8.834 | 18.551 |
| 926 | 12 | 2.455 | 8.542 | 0.048 | 22.987 | 48.272 |
| 927 | 18 | 10.105 | 12.602 | 1.228 | 59.940 | 125.874 |
| 928 | 14 | 19.076 | 36.982 | 50.315 | 50.300 | 105.630 |
| 929 | 6 | 1.271 | 0.899 | 0.000 | 6.795 | 14.270 |
| 930 | 15 | 5.449 | 8.574 | 0.204 | 23.338 | 49.009 |
| 911 | 64 | 18.781 | 52.355 | 67.724 | 87.397 | 183.534 |
| 912 | 47 | 43.830 | 53.553 | 55.815 | 111.840 | 234.865 |

For instance, on 919 the outcomes alone give a conditional
past-cone floor above 51.4 in those units with the stated
allowance. Trusting the exact scalar drive raises it to 269.08.
On 925 the drive predicts a nonzero comparison even at the
[quiet regional cut](READOUT_COMPLETENESS.md). The opening
test on that history is inconclusive. The load and six-component
bounds overlap and must not be added.

A driven surface produces these same readings. Predictive
success checks the input to the proposed gravity test and does
not select Maxwell propagation in depth. The comparison covers
six combinations of the opening offers, well short of all
measurements in the journal.

## Reproduce

Run from the repository root with the model environment.

    python -m model.candidate_laws.unison_latch.light.reciprocal.sky_flux
    python -m model.candidate_laws.unison_latch.light.reciprocal.beam
    python -m model.candidate_laws.unison_latch.light.reciprocal.quiet_reference
    python -m pytest -q model/candidate_laws/unison_latch/light/reciprocal/test_sky_flux.py

In the Lean directory compile the finite implications separately.

    lake env lean ../model/candidate_laws/unison_latch/light/reciprocal/LatchFlux.lean
    lake env lean ../model/candidate_laws/unison_latch/light/reciprocal/Beam.lean
