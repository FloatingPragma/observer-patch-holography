# Return Vote

**Archived research candidate.** [Fold](../../candidate_laws/fold/README.md) now tests a joint question on retained inputs. Return Vote remains the comparison for autonomous question selection and agreement around a closed corner. The scorecard belongs to the archived release.

[Standard scorecard](SCORECARD.md) · [Executable rule](law.py) · [Calibration and turns](CALIBRATION.md) · [Entropy minimum](A3.md) · [Quantum test](QUANTUM.md) · [Lean proofs](lean/README.md)

**Send every vote around its corner. If a vote returns reversed or the votes tie, try again. Otherwise keep the orientation that changes fewer votes.**

Return Vote is an experimental repair law. The same two proposals at a contact choose which question to ask and which way to vote. Every participant can check the decision when its own vote returns. The final OPH law remains open.

## What changes from Rays

[Archived Rays](../../archived_laws/rays/README.md) chose a start on each circuit, supplied an opening polarity and scheduled the questions. Return Vote removes all three choices and tests the closing comparison as well. This changes what observers should see. On a five-contact corner, compare two particular lists of port questions. In one list every question is the same. In the other, one question moves to a neighbouring port. Summing over the signs, the first list is **5/3 as likely** as the second. Choosing the list uniformly and keeping it through retries would give equal probabilities. The [derivation](A3.md) makes this prediction before any fit.

## One repair

1. Around each vertex of the [screen](screen.py), five or six homes meet in a cycle. Each contact has two authors. Each home compares an incoming contact with its outgoing neighbour.
2. At each contact draw two independent uniform points in a three-dimensional unit ball. Sort the larger radius into twelve equal-probability bins to choose a port. Keep the direction with the larger absolute projection on that port. Measure its signs on the incoming and outgoing ports with the [two-probe actuator](instrument.py).
3. Send the incoming sign around the corner. At each crossing flip a travelling vote exactly when the two measured signs differ. Each home counts each vote once. A reversed return makes the whole corner retry. So does a tied sum. On success each home takes its local majority. Both authors measure the resulting signed commands and compare the complete readings.
4. Publish the agreed pairs. Two neighbour exchanges complete the local corner records. Then each home forwards fresh pairs until no more arrive. An identical copy adds nothing. Conflicting copies are rejected. The observer's clock counts its own nonempty additions.

## What the law establishes

**A1.** The [architecture check](ARCHITECTURE.md) traces the oriented boundary, internal and external seams, triple overlaps, local readback, checkpoints and degree-one refinement to the native 20- and 80-home screens. The machine specifies the full real-strength actuator. This finite result carries no claim about level 202.

**A2.** Transport permutes the twelve port coordinates of both measured columns and preserves the last coordinate. The changes of chart cancel on composition. At a retained vertex the same addresses and coupled proposal streams give the same comparisons on refinement. The new homes can receive those pairs at different local additions. The [proper-turn argument](CALIBRATION.md) uses the supplied continuous actuator.

**A3.** For independent projected crossings, a reference that releases a corner only when all its comparisons agree gives a unique constrained entropy minimum on the specified cover of committed records. The certification rule and the choice of reference matter. The [proof and controls](A3.md) state the assumptions.

**Gauge forcing.** On this architecture A1 and A2 supply all four conditions for the [Standard Model Lie algebra](GAUGE.md). The equal push is the unique central direction. The global gauge group, charges and matter representations remain open.

**Quantum emergence.** The [last delivery](QUANTUM.md) has an exact trace representation of dimension three or four. Equal effects have equal weights on this family. The completed journal lacks a sharp measurement required by the full event theorem. A fresh choice of measurement before commitment would require its own derivation from this repair.

## What the first delivery predicts

The [first-pair comparison](corner_spectrum/README.md) predicts the last direction while hiding the second addition. Unequal first directions give two irrationally related logarithmic gaps in this representation. The ordinary detector leaves equal gaps statistically viable. No phase advance is inferred.

The optional arguments to [the service](law.py) let [Return Probe](../return_probe/README.md) and [Return Chord](../return_chord/README.md) run different instruments on the same circuit. Both change the experiment. Only the default call supplies records for this law.

## Observer records

Observer 3 receives the same signed question at address (6,0) on both screens for each coupled seed. The local addition number changes. Rows sharing a seed reuse the old corners.

| Homes | Saved run | Addition | Port and sign | Committed pairs | Provisional ballots |
|---:|---|---:|---|---:|---:|
| 20 | [23123001](records/free20_23123001.json.gz) | 1 | 6 negative | 60 | 165 |
| 80 | [23123001](records/free80_23123001.json.gz) | 8 | 6 negative | 240 | 753 |
| 20 | [23123002](records/free20_23123002.json.gz) | 1 | 4 positive | 60 | 110 |
| 80 | [23123002](records/free80_23123002.json.gz) | 8 | 4 positive | 240 | 860 |

## Reproduce the comparison

From the repository root with the model dependencies installed, run

```sh
python -m model.archived_laws.return_vote.run
python -m model.archived_laws.return_vote.architecture
python -m model.archived_laws.return_vote.instrument
python -m model.archived_laws.return_vote.projection
python -m model.archived_laws.return_vote.quantum
python -m model.archived_laws.return_vote.run --homes 20 --seed 23123001 --observer 3
python -m pytest -q model/archived_laws/return_vote
bash model/archived_laws/return_vote/lean/check.sh
```

The [replay](run.py) compares newly generated records against the [saved runs](records/). Each file separates the delivered journals from the attempted votes used to audit the calculation. The seeds reproduce these particular trials. The probability proof assumes fresh independent proposals and fair service.
