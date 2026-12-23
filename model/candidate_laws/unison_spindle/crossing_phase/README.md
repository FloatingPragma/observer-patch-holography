# Where does the hand turn when two homes exchange it?

**Two detector settings can locate an opening turn on one published Spindle exchange at the level of exact probabilities.** With only the original detectors, even exact probabilities permit half the turn to occur during the exchange. With both, a [measurable contrast](IDENTIFICATION.md) bounds the turn away from the opening, including random splits. The theorem requires one shared timing split or distribution across the two directions and detector settings, and a calibrated total turn. It does not derive that total from the exchange.

[Observation plan](PLAN.md) · [Inference](METHOD.md) · [Original signs](measured.json) · [Two-way test](PAIRS.md) · [New analyser plan](DETECTOR.md) · [Minimum delay test](DELAY.md) · [New signs](detector.json)

## 1 · Substrate

Use Level 2 Unison Spindle and matched Unison Loom at two disjoint panels of 384 bookings. The full Collider runs reached consent and final delivery. The readers at homes 0 and 319 compare the same records. Count every closing sign once per apparatus. The final law has not been found.

| Seeds at stride 1,000 | Spindle manifest SHA-256 | Loom manifest SHA-256 |
|---|---|---|
| 39131002 to 39514002 | `1a5e0ec2d98ac2d2dbb5a99a3c9fa0948eccdb436b28a1a7753dcc9e415c33fa` | `e5ac34fae10cd36082bbbf5741ffb2ac826a60fd4284d558f7ea13015b748094` |
| 40131002 to 40514002 | `8ed4bafa8e7951a49bcdb0baa30eff5bc4759cc5523db2e9b4b834b1c44c909e` | `168b675b7b3b92d3c1bea97ef09dc1878c3ef1bc7530de6d1d578d84ec045510` |

These are the two ordinary arms from [the orientation](../relative_orientation/README.md) and [the memory](../../../archived_laws/spindle_projection/README.md) experiments. No sign from the altered memory enters. Take reports 2 through 52 or the earlier stop. Each selected hand starts at reset, makes exactly one crossing in that report and keeps its load mark. The two paths through the records agree on 425,555 signs per law. The old three-position calculation and the new one first disagreed by more than our initial numerical guard of $10^{-7}/32$ per amplitude coefficient. We kept every crossing. A second walk through all local slots gives a maximum sum of coefficient differences of $2.35\times 10^{-8}$ over all 17 terms. To cover both checks we use the larger of that sum and nine times the worst difference on the nine collapsed terms. For this amplitude bound $d$ we pad each probability by $10^{-7}+2d+d^2$, less than $2.34\times10^{-7}$. This is a numerical allowance. The separate [published example](IDENTIFICATION.md) uses interval arithmetic.

## 2a · Observer measurements

### What the original signs locate

Compare the opening turn $A$, a turn $B$ between sending pulses and transport, an optional turn $D$ immediately after transport and a final turn $C$ after the receiving pulses. The link column concerns $B+D$. The high phase is free. Within each law assume independent sign trials given ordinary settings and an arbitrary joint distribution of angles common to these settings.

Each entry is an interval for the mean sine, rounded outwards. A zero value remains possible at the link and the final read.

| Law | Low rotations allowed | Opening | Link | Readout |
|---|---|---:|---:|---:|
| Spindle | Three | 0.425 to 0.531 | −0.044 to 0.060 | −0.053 to 0.029 |
| Spindle | Four | 0.425 to 0.531 | −0.078 to 0.098 | −0.084 to 0.056 |
| Loom | Three | −0.065 to 0.029 | −0.033 to 0.061 | −0.052 to 0.029 |
| Loom | Four | −0.064 to 0.030 | −0.040 to 0.121 | −0.097 to 0.030 |

These simultaneous bounds use an error allowance of 0.01. On Spindle a full π/6 low turn on every link predicts a sine of 0.5 and fails both comparisons. An opening rotation is needed. With four locations the mean cosine deficit on the link is at most 0.128. The corresponding bounds on opening and closing are 0.190 and 0.074.

If the opening, link sum and closing are each between zero and π, concavity of sine gives a mean opening of at least 0.439 radians. The [moment bounds](METHOD.md) give mean link and closing turns below 0.299 and 0.173 radians respectively. If the total low turn is also fixed to π/6, the mean turn anywhere after the opening is below **0.084 radians** by subtraction from the unrounded lower bound. These conversions depend on the indicated branches.

### What changes with the other detector?

For the [paired test](PAIRS.md) the two hands must exchange places in one report and satisfy the selection in both directions. Allow a timing split specific to each such exchange. Hold the low total at π/6 and the high total at the calibrated Spindle value. Of 77,885 reciprocal exchanges, the numerical test finds 2,011 shared splits with half the turn on the link that preserve both original probabilities within the stated assumptions. At 1,005 of these, switching the analyser changes the predictions of the two timing hypotheses by over a percentage point on at least one leg. The remaining searches are inconclusive. The [interval proof](IDENTIFICATION.md) is a separate example from the original archive.

The [new instrument](detector.mjs) switches the phase of every Spindle detector. It keeps both the dynamics and reset and uses hand stream 639. Every booking runs again from preparation. The experiment consumes the new signs only. The new deliveries at 0 and 319 have manifest SHA-256 `6ff6ebfb7963ce29b8fc4d34ddfa77bf7f3c31f004b9c362f62333369810fa64`. The [Python replay](replay.py) independently checks the transactions, signs and seals, sharing the portable field arithmetic. The new signs reject the joint prediction that every selected pair uses its specified alternative timing box across the detector change. The log product is 9.82 against the boxes and −10.20 against the ordinary opening, with threshold 7.60 in each direction. This uses all 4,022 legs including 1,059 positive signs. The score uses each setting's probability. Total positive counts alone are close under the forecasts (1,094.17 and 1,088.50).

A [separate repeat](REPEAT.md) at the most informative setting used 256 complete runs with fresh hand draws. At report 21 of L2-40234002, homes 31 and 29 report 35 and 21 positives respectively. The [repeat scores](repeat.json) are 6.29 and −6.54. Its manifest SHA-256 is `cdb0b39180c4dd6ef71d0a4d60edfe4a8af45f4f1cdb224baba17b860b1f7583`. Neither score clears 7.60. We keep this inconclusive test separate from the panel.

### How much variation can the conclusions tolerate?

Permit every crossing to have its own timing distribution on the same calibrated simplex. Now a [continuous comparison](DELAY.md) on the switched signs alone rejects even a link contribution of at least **one twelfth** of a step on every selected crossing. Each row has an error allowance of 0.001. The final column is a lower bound on the share of the timing distributions below that limit, averaged over all 425,555 settings, rounded down separately. A bound for a smaller limit also holds at any larger one.

| Proposed minimum on every link | Informative signs | Log product against minimum | Minimum share below limit |
|---|---:|---:|---:|
| 1/12 step | 131,618 | 8.13 | 0.34% |
| 1/6 step | 162,741 | 33.43 | 3.50% |
| 1/4 step | 176,728 | 75.07 | 4.19% |
| 1/2 step | 198,149 | 301.83 | 4.40% |
| 3/4 step | 212,853 | 678.63 | 4.13% |

These bounds exclude universal minima. They leave room for substantial delay at particular settings.

### Can a single receiving home set a limit?

In [2,048 new settlements](SINGLE.md) of L2-40234002, home 29's switched detector gave **212 positives** at write 21. Hand streams 896 through 2943 are disjoint from both previous tests. The [receipt](single.json) has manifest SHA-256 `a32257f6f8a004f11c51b761651aeac663bd7c40eddaec7a73cf9d6b30521cd3`. With independent signs, nonnegative angles and the same calibrated totals, the one-sided probability bound at error 0.001 is 0.08028. The planned upper limit on the mean low turn after opening is **0.27972 radians**. This misses the half-step threshold of π/12. It uses no matched timing between homes or detector phases.

An [exact tail calculation](TAIL.md) chosen after observing 212 reduces the limit to 0.2562 radians on these same data. The count is also low compared with pure opening. Both findings prompted an independent check.

On the [independent confirmation](CONFIRM.md), home 29 gave **248 positives in 2,048 further runs**. The [new receipt](confirmation.json) has manifest SHA-256 `a25ff1d5ab46cfa8ec10958943842bc53a69f60d38fe64920a4bcb6f71199f68`. The prespecified upper tail under a mean of at least half the step after opening is below $2.25\times 10^{-9}$. The one-sided limit at error 0.001 is **0.14854 radians** or 28.4% of the low step, rounded upwards. Even the original bound now gives less than 0.17413 radians. The low count relative to pure opening did not recur. Neither analysis pools trials with the preceding experiments.

## 2b · Shared events

The two receivers can check the same exchanges and the detector addresses. The calibrated chart, rate and reset connect those exchanges to the sign forecasts. The low phase outside the link can occur during local operations. The two ends have no separately timed departure and arrival here. Each closes with a reset. In particular a reverse transfer carries a fresh hand. The records still admit different physical durations and whole-turn aliases without a branch restriction. OPH-09 stays open. No mass, gravity or particle identification follows.

## Replay

Use [Collider b07fd7d13](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) and the model environment. Set COLLIDER to that checkout. First produce REPEAT by the [orientation replay](../relative_orientation/README.md#replay) and MATCHED (the folder called PANEL) by the [projection replay](../../../archived_laws/spindle_projection/README.md#reproduce). Set RUN to a new directory outside the checkout. The commands regenerate every comparison from the deliveries.

~~~sh
mkdir "$RUN"
p=model.candidate_laws.unison_spindle.crossing_phase
kernel="$COLLIDER/docs/kernel"
python -B -m "$p.interval"
python -B -m "$p.records" "$REPEAT" "$MATCHED" "$kernel" "$RUN/panel.npz"
python -B -m "$p.check" "$RUN/panel.npz" "$REPEAT" "$MATCHED" "$RUN/errors.npy"
python -B -m "$p.measure" "$RUN/panel.npz" "$RUN/errors.npy" > "$RUN/measured.json"
python -B -m "$p.generate" "$COLLIDER" "$RUN/other"
python -B -m "$p.replay" "$RUN/other" "$kernel"
python -B -m "$p.detector" "$RUN/panel.npz" "$RUN/measured.json" "$REPEAT" "$MATCHED" "$RUN/other"
python -B -m "$p.repeat" "$COLLIDER" "$RUN/repeat" "$MATCHED" "$RUN/panel.npz" "$RUN/measured.json"
python -B -m "$p.single" "$COLLIDER" "$RUN/single" "$MATCHED" "$RUN/measured.json"
python -B -m "$p.single" "$COLLIDER" "$RUN/confirm" "$MATCHED" "$RUN/measured.json" --confirm
python -B -m pytest -q model/candidate_laws/unison_spindle/crossing_phase
~~~
