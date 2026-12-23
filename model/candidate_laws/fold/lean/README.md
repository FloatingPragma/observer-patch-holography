# Lean checks for Fold

[Fold](../README.md) · [Local quantum measurements](../QUANTUM.md) · [Repository toolchain](../../../../Lean/README.md)

Two observers compare the signed pulses they receive on a shared seam. One proof checks the numbering and orientation of the cell. The other gives conditions under which complete records determine unique Born probabilities. Fold is a candidate. These proofs cover parts of its [scorecard](../SCORECARD.md).

From the repository root, with the [Lean environment](../../../../Lean/README.md#building) installed, run

```sh
bash model/candidate_laws/fold/lean/check.sh
```

The [runner](check.sh) builds the imported modules and checks each local file separately. Each proof prints the axioms of its main declarations.

## The native cell

[Cell.lean](Cell.lean) constructs `Fold.Cell.packet`, a [boundary packet](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean) on twelve ports. A bijection takes the native edges and the ordered, oriented faces to the library's cell. The checks also cover the seam inventory, opposite ports and the cyclic order of the five distinct neighbours at each port, including the closing step.

The [Python comparison](test_cell.py) checks the literal data against the implementation. This is the local combinatorial part of A1. The federation, complete infinitesimal port response and physical action of turns need their own evidence.

## From finite records to a unique probability rule

[DenseRecords.lean](DenseRecords.lean) uses the repository's [record types](../../../../Lean/EventAlgebra/OperationalBornBridge.lean#L39). Each experiment has finitely many complete outcomes. For a fixed preparation, their weights are nonnegative and sum to one. Separately, their positive complex matrices sum to the identity. An event groups outcomes of one experiment. Its effect is the sum of their matrices.

The theorem `EventAlgebra.DenseRecords.unique_record_born` assumes two further properties.

* `DensePairs` requires every two effects whose sum is an effect to be limits of disjoint events in the **same experiment at each step**.
* `Stable` requires one function on effects that gives the limit of the weights along **every** sequence of events whose effects converge to the given effect.

Constant sequences fix the value on actual events. Pairing with zero approximates any single effect. Taking the union of the two disjoint events proves additivity in the limit. The [finite Busch–Gleason theorem](../../../../Lean/EventAlgebra/FiniteBuschGleason.lean#L1133) gives a density matrix. Continuity of its trace predictions and density of actual events prove uniqueness even when competing matrices are compared only on those records.

The [written derivation](../QUANTUM.md#complete-records) identifies the weights, matrices and two hypotheses for Fold under ideal fresh draws and the registered update. Lean checks the implication from those inputs. The probability integral, the comparison with Python and the construction of approximating programmes are mathematical arguments outside these files.
