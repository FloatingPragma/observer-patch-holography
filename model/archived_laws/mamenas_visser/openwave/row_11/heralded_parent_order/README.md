# Orthogonal parents and transported daughter frames

Both simulated stations recover the daughter cycle **0 → 1 → 2 → 0** after heralding exact Cartesian parent lines on the 240 archived level-12 and level-13 donors. The axial control reverses the cycle. Recording the route before the final comparison gives the reversed cycle for both inputs. On routes recorded after each contact, the transported-frame reader recovers the original parent line at every arrival. These comparisons rule out impure parent tags as a necessary explanation and show how passive rotations can generate the flagged cycle. [Design](DESIGN.md) · [Count records](records.json.gz) · [Archived USB excerpts](../held_daughter_order/sources.json.gz)

## Which readings settled it?

The two stations ran independent preparation and detector banks. Each parent copy supplied three possible marked-sector readings, with only the requested line admitted. The rank-one result fixes the material for the next contact. The recorded limits use the number of admitted parents, including every neutral emission refusal, and retain the initial refusals separately. For each tag the terminal detector reads all three signs, the location of the mark and one orbital line. Between 25.9 and 73.6 billion parent admissions per tag and bank give seeded simulated counts with simultaneous 99% coverage for the compared terminal frequencies. The conditional finite probabilities are calculated directly. All three target masses remained held out. [Executable instruments and independent flagged forecast](measure.py)

| Arrival reader | Upper circular emission | Matched axial input |
| --- | --- | --- |
| Coherent retained face, fixed Cartesian lines | 0 → 1 → 2 → 0 | 0 → 2 → 1 → 0 |
| Route recorded before the last contact, fixed Cartesian lines | 0 → 2 → 1 → 0 | 0 → 2 → 1 → 0 |
| Route recorded at each contact, transported Cartesian lines | Original line on every arrival | Original line on every arrival |
| Ordinary posted service | Zero terminal arrivals | Zero terminal arrivals |

Every coherent emitted direction has a calculated gap of about 0.0091 percentage points per admitted parent including emission refusals. At both levels and stations, even the smallest simultaneous lower bound exceeds 0.0057 percentage points. On either retained arm the total probability of reaching the final port is $3/16$ per admitted parent start with the matched one-half emission admission. On the `++-` word, all reaching branches apply the same last marked rotation, so conditional daughter frequencies on that word agree between modes and recording settings even when their arrival rates differ. [Earlier emission and route controls](../../row_24/current_coincidence/README.md) · [Direction theorem](../../observer_metrology/electron_roles/DaughterOrder.lean)

## What follows from the recorded routes?

On a given three-sign word, the two early routes that reach the terminal port apply the same marked rotation $R_3 R_1$. The late route applies $R_3 R_2 R_1$. Recording incoming order before the final comparator distinguishes the late route. The early neutral amplitudes have a squared norm $2+2s_2|\langle W,N_1 V\rangle|^2$, where $s_2$ is the middle sign and $V,W$ are the independently supplied incident and reference orbitals. Summing the two middle signs cancels the overlap term because the early marked rotation is independent of $s_2$. The late neutral factor has unit norm. The all-sign sum therefore equals a sum assigning weights $2/64$ and $1/64$ to the two marked rotations for each word before accounting for source admission. This exact prediction applies to any normalized incident orbital, and linearity extends it to mixtures. The full outcome laws reproduce the separate rotation forecast for both measured inputs.

In a matched orthonormal preparation and detection frame, the squared entries of each rotation have row and column sums one. The flagged arrival matrix therefore has equal row and column totals. The finite balance theorem gives equal directed differences around the three pairs, so every strict direction in such a flagged comparison lies in a cycle. With an actual route tape, the same rotations carry the calibration frame to the receiver. Each corrected record then gives the original line. The coherent emitted direction change is a dependence on the incident orbital and retained paths. Identifying charged species requires a current whose measured parent and daughter records distinguish the species after these orbital and route controls. [Finite balance theorem](BalancedArrival.lean)

Read-only replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.heralded_parent_order.measure
```
