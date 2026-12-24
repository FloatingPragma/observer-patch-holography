# Does the measured hand turn at the logarithmic rate?

[Fold](../README.md) · [Prediction and derivation](MODULAR.md) · [Plan](RACE_PLAN.md) · [Counts](race.json) · [Checks](test_race.py)

**2a · Observer measurements.** Both source readings and both turn settings passed the planned comparison on the 20-home and 80-home spheres. The phase and contrast come from one rule. Counting every arrival gives a distinguishable result. **2b · Shared events.** All homes agreed on each report. A separate [reader](readback.py) takes only the seam and sign of each report and recovers both stops, both record counts and the corrected terminal reading.

The resolution, the stop rule and the hand are supplied. The reference is local to these preparations. A universal clock, proper duration, an identified particle and the final law remain open.

## What arrived

The entries are means of corrected terminal signs. Each pair lists X then Y on separate sets of 1,024 releases. The turn settings are cosine and sine. The control turns at every continuation of either race, in the same direction as a record would turn the hand.

| Source plus probability | Turn | Predicted | 20 homes | 80 homes |
|---:|:---|:---|:---|:---|
| 4/5 | (4,3)/5 | 0.467, 0.512 | 0.484, 0.523 | 0.465, 0.539 |
| 4/5 | (12,5)/13 | 0.748, 0.441 | 0.752, 0.412 | 0.742, 0.457 |
| 9/10 | (4,3)/5 | 0.154, 0.598 | 0.178, 0.594 | 0.162, 0.629 |
| 9/10 | (12,5)/13 | 0.551, 0.622 | 0.557, 0.629 | 0.518, 0.619 |

| Source plus probability | Control Y prediction at (4,3)/5 | 20 homes | 80 homes |
|---:|---:|---:|---:|
| 4/5 | 0.222 | 0.217 | 0.287 |
| 9/10 | 0.137 | 0.109 | 0.184 |

The simultaneous radius is below 0.128 under independent ideal proposals within each arm. The union bound allows dependence between the two arms. All 20 intervals include prediction. All eight ordinary Y intervals exclude zero. At the first turn each arm excludes the other's Y prediction at both source settings and both sizes. These comparisons test the predicted fringes directly. No frequency was fitted and no phase was unwrapped from noisy data.

The 20,480 releases including controls issued 1,130,108 comparisons in total, before service reversals. The two arms have matching lengths, ranks and source histories at fixed seed. The pre-run [correction](RACE_PLAN.md) matters. The arms changed 5,742 B answers at changed directions. Even a fair comparison can change sign at a different setting on the same pair of proposals. All unchanged questions before the terminal test gave the same packets. The comparison of arms uses both replays. Reading one hand needs only its own reports.

## Scope of the test

The preparations use $(u,0,w)$ at C with $(u,w)=(4/5,3/5)$ or $(3/5,4/5)$. The [local comparison](LOCAL.md) measures the corresponding two populations and the product of those populations in separate services. The prediction above uses the probabilities of the registered apparatus. Independent preparations with the same probability of each source sign predict the same fringe here. The [local joint reading](LOCAL.md#what-changes-under-an-extra-reading) can distinguish some such preparations.

A controller able to synthesize the same conditional responses remains compatible with these observations. The appointment is tied to both stopping records. Inserting a wait without another question leaves this hand unchanged. A change of source here changes its generator and noise. A gravitational redshift would need an independently calibrated clock whose generator stays fixed.

## Replay

~~~sh
python -m model.candidate_laws.fold.transfer.race --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_race.py
~~~

Each size has eight rows in table order, X followed by Y. The columns count positive corrected answers, questions, positive continuations, positive records, negative continuations, negative records, control positives and changed B answers. The last two columns are zero when the row has no control. The question count excludes the equal-length control. The SHA-256 digest covers ordered batch digests. Each batch hashes the binary digests of 32 packed releases with any paired control immediately after its ordinary release. The first seed of each batch repeats in reverse service order. All ranks are sampled through Fold. The prediction uses independent ideal proposals. The receipt is for deterministic seeded replays.

The service fails loudly on reaching a guard without a decision. No trial reached a guard. In the ideal calculation the probability of hitting either race limit in one appointment is at most $2(9/10)^{512}$. At most 1,024 insertions occur before those guards. The chance of 512 consecutive rejected blocks at any of them is at most $1024\,2^{-512}$ by a union bound.
