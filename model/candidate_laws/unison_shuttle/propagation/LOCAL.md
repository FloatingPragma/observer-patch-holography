# Predicting the next impulse from recorded turns

**On the reserved sphere both instruments resolve an improvement
over the imaginary history alone and over a zero prediction.**
The improvement survives projection onto the first 63 modes.
The smallest three, eight and fifteen remain unresolved.
Reversing the turn and refitting also works. These data do
not identify the sign of the turn by this test.

[Earlier plan](LOCAL_PLAN.md) · [Earlier scores](local.json)
· [Reserved comparison](HELD_PLAN.md) · [All 100 scores](held.json)
· [Independent calculation](audit_local.py)

## 1 · A new complete settlement

Take the first nonempty neutral random opening from 919001.
Seed 919006 has 187 pairs on 1,280 homes. [Run](held.py)
ordinary Shuttle without pulses or selection on duration.
The [Collider execution and alternative legal replay](../run.py)
agree through consent after 1,717 active writes. All homes
finish at one. The [manifest](held_l3/manifest.json) pins
the kernel, three native files, two plans, [angular reader](read.py)
and [local predictor](local.py). The projection and score
wrapper [bands.py](bands.py) implements the planned cutoffs.
The wrapper was written after the run started. Its code is
outside the four frozen hashes.

At seal 1,765 observer 0 can compare the reported contact
words, opening and closing meters and complex trace readings.
Observer 1279 seals at 1,761. Their [active commitments](held_l3/receipts.json)
match. Count one history. The [decoder](../records.py) builds
each survey from the delivered reports. It checks both
endpoints, the priority order and the stop flags. Neither
the random seed nor an internal field trajectory enters the fit.
Write $t$ labels the originating records with reference spacing
$\pi/(6\log 3)$. Remote data become available at the seal.
Forecasting on replay tests temporal prediction in these labels.

## 2a · Inputs allowed before the next reading

For target $t$ use only labels through $t-1$. Fit one ridge
regression across 642 rings, using the 32 most recent completed
pairs of inputs and next imaginary combinations, with penalty
0.01 per row. The first fit pairs inputs 96–127 with readings
97–128 and predicts 129 from 128. Repeat through label 1,716.
The final opening is needed to check the last prediction.

Use eight lags of both imaginary channels. The full predictor
also takes four recent closing readings advanced to their
common label by intervening transfers. Average them and take
the signed circulation around each ring. Sum over one, two
and four labels. For each duration use both rotation angles
from the [plan](LOCAL_PLAN.md), their sines and the imaginary
parts of the rotated traces. Include the latest transferred
circulation. The omission control removes both the current
contribution to the angles and that last feature. The reverse
control changes the signs of the angles before refitting.
**Closing readings enter the prediction. Opening means never
do.** Earlier imaginary outcomes enter later fits.

Predict $p_t=-B\hat z_t$ with the [same incidence convention](README.md).
Compare two estimates of the impulse. The first uses the
imaginary trace combination at $t$. The second uses the
difference of opening means $Y_{t+1}-Y_t$ on the edges minus
the signed transfer $f_t$. The latter transfer is needed to
score the prediction and is withheld from the fit. Both
instruments see the same underlying process. Their errors
come from separate channels under the stated calibration.

For a competing forecast $q$ and an orthogonal projection onto
retained edges or modes let $d_t$ be the projected $p_t-q_t$
in edge coordinates. The reduction in summed squared error
at observation $o$ is

$$
G=\sum_t d_t^\top(2o_t-p_t-q_t).
$$

For the imaginary reading, $d_t$ can depend on earlier errors.
Conditional on the steering and ideal signals, the exponential
Gaussian bound in the [radial test](RADIAL.md) gives half-width

$$
\min_{\lambda=2^{-j},\ 0\le j\le20}
\left(\frac{\log(42/\alpha)}{\lambda}+\frac{\lambda V}{2}\right),
\qquad V=4(39/25)\sum_t\|B^\top d_t\|^2 .
$$

For the electric estimate condition also on the trace readings.
An opening mean has variance 3. Two successive differences
share one opening with opposite signs. The two-sided normal
interval uses variance $12\sum_t\|d_{t+1}-d_t\|^2$, padding
the sequence by zero at both ends. Use $\alpha=0.01/60$ for
the earlier surveys together and $0.01/100$ for the reserved
one. These intervals cover detector error on the histories.
They exclude uncertainty about different random starts.

### What changed on the reserved sphere?

The entries give gain and simultaneous half-width rounded to
one decimal, in summed squared native units. Positive favours
the full forecast. Keep a preference only when both lower
limits exceed zero.

| Retained modes | Alternative | Imaginary meter | Electric meter |
|---|---|---:|---:|
| All | History alone | 16,956.6 ± 1,569.1 | 17,337.9 ± 1,116.3 |
| All | Zero | 34,865.4 ± 2,350.9 | 35,442.9 ± 2,211.0 |
| All | Omit transfers | 434.1 ± 229.8 | 376.6 ± 349.6 |
| All | Reverse angles | 167.0 ± 335.7 | 264.1 ± 500.7 |
| First 63 | History alone | 138.2 ± 51.1 | 121.2 ± 98.8 |
| First 63 | Zero | 328.3 ± 92.3 | 306.6 ± 248.2 |
| First 27 | History alone | 20.5 ± 16.1 | 18.5 ± 41.3 |
| First 15 | History alone | 5.4 ± 13.4 | −0.9 ± 22.7 |

There are 1,588 targets and 1,920 edges per target. For scale,
the expected summed detector noise across the original edges is
$1588(39/25)4(12/5+630/6)$ for the imaginary estimate and
$1588\cdot1920\cdot6$ for the electric estimate. The full gains
over zero are about 3.28% and 0.19% of those respective noise
totals. These ratios say nothing about the fraction of the
underlying physical variance explained.

At ranks 63, 144, 261, 501 and all 641 circulating components,
both meters favour the full forecast over history and over zero.
The first 27 resolve these contrasts only on the imaginary
meter. The cutoff 0.5 repeats the first 15. Only rank 501 and
the full projection distinguish the omission on both meters.
No resolution distinguishes reversal on both. On the two
earlier surveys the full comparison beats history, zero and
omission, and separates reversal only on the longer history.
Neither earlier survey establishes the gain in the first 15
or first three modes.

## 2b · What the prediction identifies

The inputs still use the full delivered records. Projecting
the predictions and outcomes tests which patterns carry
predictable information. It gives no sharp physical scale and
does not establish that smooth inputs suffice. A surface with
memory remains compatible. The [quiet-edge comparison](FOCUS.md)
tests what the electric instrument measures when neither
endpoint moves charge during the write.

[Replay and checks](../REPLAY.md#replay-the-field-predictions)
