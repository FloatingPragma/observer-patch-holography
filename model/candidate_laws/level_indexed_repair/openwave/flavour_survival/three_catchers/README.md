# Can three measured transitions distinguish coherent propagation from a guide's memory?

Two rows of a three-outcome experiment predicted all three counts in the held row. The complete table admits a unitary description. When a second unit was launched through the tag just observed, **every one of the 27 joint outcome probabilities differed** from the prediction for independently reset stages. The original input still mattered after the intermediate tag had been recorded and re-prepared. [Complete count tables](readings.json) · [Replay](replay.json)

| Prepared tag | Caught at tag 0 | Caught at tag 1 | Caught at tag 2 |
| --- | ---: | ---: | ---: |
| 0 | 786 | 392 | 280 |
| 1 | 280 | 786 | 392 |
| 2, held | **392** | **280** | **786** |

Each row has 1,458 separately prepared first releases. The orthogonality discriminant below is positive. A fully classical description also fits the entire table exactly. Choose a cyclic shift of the three tag labels by zero, one or two with probabilities 393/729, 196/729 and 140/729, respectively. Even the forward-minus-reverse difference of 56/729 for tags 0 and 1 is reproduced.

## The three-reading test

On the Level 202 six-home ring, group opposite entrances and opposite catchers into three pairs, numbered 0, 1 and 2. To prepare one tag give one work unit to either member of its pair on separate copies. Use both members equally across all 729 prepared door settings. A payment signed by a ring worker and its own outer catcher is the outcome. Each enrolled launch reaches exactly one catcher. The observers read their own payment pages and compare the two ends of each transfer. [Registered test](PLAN.md) · [First-flight measurements](../../../experiments/particle_identification/photon/static_response/target_work/paired_releases/README.md)

Write Pᵢⱼ for the fraction of launches from tag i that reach j. If the two sets of tags were complete orthonormal preparation and measurement bases connected by one unitary operation, each Pᵢⱼ would equal the squared modulus of a matrix entry. Each row and column must then sum to one. The first two rows predict the entire third row before opening its catches.

For the first two rows to be orthogonal, three complex numbers with lengths √(P₀ⱼP₁ⱼ) must sum to zero. They can do so exactly when the lengths form a triangle, including the degenerate case. Put a, b and c equal to the squares of these three lengths. The exact inequality is 4ab − (c−a−b)² ≥ 0, including cases with a vanishing entry. For three rows these tests suffice. Choose phases that close the triangle and complete the two orthonormal rows by a third unit vector. Column normalization then gives the predicted third row. Feasibility shows the probabilities could be those of a unitary. It does not identify phases, an oscillation law or coherent physical propagation.

## What measuring the intermediate tag predicts

On recording j, fund a new unit at one of the two entrances assigned to j, with each used equally. If each stage is a new independently drawn apparatus calibrated by P, the observed sequence j then k has probability PᵢⱼPⱼₖ. This is the prediction for **measurement followed by fresh preparation**. A coherent unmeasured intermediate state has a different composition rule.

Compare two controls. In the first, take the second flight from the *untouched* original door setting on a new copy. The two flights share a guide setting even though the first cannot have turned the second's doors. In the continuing experiment, use the settled bank after the first flight. The first entry into the second near catcher fixes the second result. If it already holds a deposit it can pay again afterwards. The reader accounts for that later transfer and every earlier signed issue. The capture itself needs no fit to source positions, flight times or energy.

| Second stage | Joint entries matching the independent-stage prediction | Largest absolute difference |
| --- | ---: | ---: |
| Same original opening, first passage omitted on the second copy | 0 / 27 | 14.28 percentage points |
| Continuing bank after the first passage | 0 / 27 | 10.41 percentage points |

For example, starting at tag 0, the independent-stage calibration predicts 5.16% for the sequence 1 then 0. The continuing guide gave **15.57%**. Comparing the unchanged and continuing guide at identical opening, source and second entrance, the first passage changed the final tag in **4,434 of 8,748** trials. Each of the two control tables uses 2,916 trials per initial tag. Both physical collar widths return identical pages.

Allow the second stage to have any new three-tag calibration. For intermediate tag 2 the chance of finishing at 1 was **227/392 (57.91%)** when the initial tag was 1, and **301/786 (38.30%)** when it was 2. Both choices of the second entrance had equal weight in each case. A fixed second-stage response to tag 2 must miss at least one of these conditional probabilities by **9.80 percentage points**. This comparison uses the largest conditional discrepancy in the observed table.

The same records give a stronger retrospective bound. At each fixed middle tag, take the three distributions of the final tag, one for each initial tag. Their 3 × 3 matrix has determinant **217171/43135680** on all three choices of middle tag. If only a binary classical record survived in addition to the middle tag, each row would mix the same two final distributions. Its rank could be at most two. The measured responses therefore require at least three values for any classical intermediate record that screens off the first input from the second-stage response. The stored record can belong to the guide.

**Scope for OW-10.** The preparation and catcher certify three operational tags of routed work. Identifying physical flavour reactions, calibrating energy and baseline, and reproducing the PMNS angles require their own records. OW-10 remains Conditional. The complete comparison uses equal weights over an enumerated door preparation; these are exact frequencies in that preparation.

Run `python3 -IBS read.py` to reconstruct the first and [continuing launches](continuations.json.gz). In the law's Python environment `python -IB acquire.py` repeats the continuing experiments on physical collar widths four and six.
