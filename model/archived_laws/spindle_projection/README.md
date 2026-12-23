# Can a clock hand remember a journey after it is read?

An [archived memory experiment](../README.md#spindle-projection) on Unison Spindle.

**Yes, in one modification of Spindle.** At the next reading
19,098 hands distinguish the retained component from a fresh
preparation, even allowing a different fixed replacement at every
address. A smaller test predicts the later sign and its source
from the first report alone. An excess of positive signs on this
panel did not recur on 384 fresh settlements. The operation and timing
convention are supplied. Physical proper time, a particle mass
and the final OPH law remain open.

[Plan](PLAN.md) · [Further controls](CHANNEL_PLAN.md) · [Derivation](METHOD.md) ·
[Measurements and manifest hashes](measured.json) · [Assessment](SCORECARD.md)

## 1 · Substrate

[Unison Spindle](../../candidate_laws/unison_spindle/README.md) records the first
sign after a trip and then prepares a fresh hand. The trip can
affect that sign. Its incoming phase cannot pass through this
reset in the hand itself. Spindle Projection keeps the measured
component at every read. A positive result fixes a ray. A
negative result can retain all four remaining modes. The
[change](retain.js) uses the existing five modes, sign and draw.
The result is a different law. Its credit stays here.

At each of 384 level 2 preparations the [Collider driver](generate.py)
executes the new memory, Spindle and Loom on all 320 homes.
Each runs through its own consent and final seals. The 33,159
active reports per arm have identical ordinary histories at
matched bookings. The altered arm and Spindle also agree on
every first sign. Loom has its own stream and free turn.
The panel uses seeds 40131002 through 40514002 at stride 1000.
Every booking has a second report.

## 2a · Observer measurements

Homes 0 and 319 each receive the records. The test uses a
hand that crossed at least once on report one, yielded a
negative there and was read again on report two. Both
turns, detectors, exchanges and their order are those of the
tested law. Conditional on the opening contrasts and transfers
of the two reports, predict the later sign using only earlier
signs. Count a copy once.

| Readings | Number | Log advantage over reset | Over loss of relative phase | Over no next turn |
|---|---:|---:|---:|---:|
| Spindle Projection | 19,098 | 8,084.70 | 1,346.40 | 2,151.93 |
| Also crossed on report two | 17,301 | 7,400.08 | 1,220.84 | 1,959.07 |
| Native Spindle | 19,098 | −9,942.08 | −4,691.91 | −1,988.91 |
| Native Loom | 18,278 | −11,745.94 | −5,364.57 | −897.35 |

The numerator in each comparison uses the projected memory with
that arm's generator. The thresholds are $\pm\log(1000)$ for
the indicated direction of comparison. The native controls
favour their own resets. The matched histories share randomness.

**An absolute discrepancy.** On the first row the forecast
expects 3,519.78 positive signs and the readers see 3,645.
An [additional check](audit.py) after seeing that count gives
a conditional standard deviation of 47.76 and upper tail
probability 0.00462 under independent draws. It convolves the
19,098 individual Bernoulli distributions. The relative scores
alone cannot establish calibration.

**Replication.** The [reserved test](REPLICATION.md) used 384
fresh settlements of Spindle Projection alone. All 31,207
active reports reached both receivers. The [new count](replication.json)
is 3,589 positives on 19,225 trials against 3,589.22 expected.
The upper tail is 0.50535. The 99% Hoeffding interval for the
mean excess probability runs from −0.01175 to 0.01173. The
forward check agrees within $2.7\times10^{-15}$. This second
panel tests only the absolute count. The first result stands.

### How general a replacement could explain the readings?

Each row below uses its own weighted count on the same negative
trials. Compare the observed value with the rival upper bound
plus the stated allowance. Each allowance uses error 0.001 under
the draw model. The projected column is the prediction for the
new memory. The [calculation](METHOD.md#which-replacements-are-excluded)
uses settings and initial signs to set the weights.

| Alternative | Upper bound | Allowance | Observed | Projected |
|---|---:|---:|---:|---:|
| Fixed state per detector parity | <0.001 | 39.85 | 423.05 | 417.76 |
| Fixed state per receiving address | <0.001 | 29.92 | 235.71 | 235.48 |
| Any fixed measurement and preparation per parity | 26.17 | 18.99 | 123.39 | 120.93 |

The third comparison lets the apparatus measure the remaining
four modes in any way and choose a new five-mode state from
the result. It tests a fixed operation on that input. Access
to the complete earlier reports could reproduce the predictions
by classical calculation. The native instruments give −19.29
and −35.67 on their corresponding third tests. The 7,215 first
positive cases on the modified arm give zero to numerical
precision on the parity test, as a one-dimensional output should.

### Predicting before the later settings

At 13,808 disjoint targets over the panel, the three partners
each meet the target first. The number selected varies from
29 to 44 per preparation. The [reader](ahead.py) predicts
the eight possible orders of the three new meter pairs and
integrates their magnitudes. It uses no second pulse, change
or sign. Later reports identify the source and answer or
establish that no qualifying answer arrived.

The forecast expects 2,363.625 qualifying readings. There are
2,381. The log advantages over reset, phase loss and a stopped
hand are 562.70, 80.93 and 108.84. Restricting to the 2,112
that crossed again gives 546.14, 80.97 and 107.63. Native
Spindle and Loom give −794.87 and −848.52 against reset on
their full comparisons. The same earlier predictions do not
count as a second independent panel.

## 2b · What the two readers can time

| Reading on Spindle Projection | Retained dimensionless step |
|---|---:|
| Two field meters, positive square root | 0.3202 to 0.3471 |
| First negative, later read | 0.3079 to 0.3660 |
| First negative, crossed again | 0.3104 to 0.3716 |
| First negative, unknown relative phase per parity | 0.1120 to 0.5000 |

The [loop comparison](../../candidate_laws/unison_spindle/relative_orientation/STEP_PLAN.md)
uses no hand signs. It finds a common product from 0.10257
to 0.12041, using each matched ordinary history once. The
sign comparisons vary only the turn after the first arrival.
They include the declared 1/3 and exclude zero on the range
from 0 to $\sqrt{1/2}$. These are outward-rounded separate
intervals. Other branches remain open. On Loom the internal
triplet comparison retains the whole range.

An unknown operation after the first read could absorb one
entire turn. The [cancellation](METHOD.md) motivates a
[longer wait test](WAIT.md) using only positives on report one
and their next readings on reports three through six.
Even allowing an arbitrary output per detector parity, all
three laws rule out a hand that advances only at its next read.
On Spindle Projection 3,794 such signs give a step from
0.2575 to 0.4040 on the tested branch. No comparison here measures
a path length, identifies an excitation or separates motion
from local delay.

## Reproduce

Use the repository dependencies, Node 22 and a clean
[Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72).
Use a new directory for the panel. The driver installs the
single memory change in a private copy. The original Collider
checkout stays untouched. The modified export uses Spindle's
wire format and lives under `projection/`.

~~~sh
m=model.candidate_laws.spindle_projection
python -B -m "$m.generate" "$LDC" "$PANEL"
python -B -m "$m.replay" "$LDC" "$PANEL"
OPENBLAS_NUM_THREADS=1 python -B -m "$m.measure" "$PANEL"
python -B -m "$m.audit" "$PANEL"
OPENBLAS_NUM_THREADS=1 python -B -m "$m.wait" "$PANEL"
python -B -m "$m.generate" "$LDC" "$FRESH" --replication
python -B -m "$m.replication" "$FRESH"
python -m pytest -q model/archived_laws/spindle_projection
~~~

Compare the manifest hashes and the modified kernel hash
with [the receipt](measured.json). Use another new folder for
the [replication](REPLICATION.md). The [Python replay](replay.py)
uses portable Collider field arithmetic and a separate vector
implementation of both branches. It checks every packet,
including the signs at delivery. An additional forward check
on all three arms reproduces the 26,313 probabilities per arm
within $2.7\times10^{-15}$ and verifies the realised routing
at every earlier target. Small differences in floating point
scores are expected across builds.
