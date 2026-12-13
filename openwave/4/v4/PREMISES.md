# Measured and supplied premises

The conclusion is conditional on the sharp launch and closed three-station protocol. The [calculation](METHOD_NOTE.md) and [local proof](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/openwave/row_04/SCOPE.md) explain the operator steps.

| Hypothesis | Classification | Receipt or consequence |
|---|---|---|
| Reciprocal enrollment and priorities 6 and 25 | Archived process | [Level 1 archive](data/level1-seed2026120113.npz), verified from [manifest](data/manifest.json) by [source](headline.py). |
| Single changed colour at 0 on two colour-1 neighbours | Supplied | Earlier locality preparation. Archived home loads at 12,16,0 were 2,1,0. No claim about a natural occurrence. |
| Two equal-charge alternatives, held exterior, links −1,−2 | Declared and supplied | [Private reading input](data/read.json). The registered link update adds zero for either label. |
| Closed partial exchange at π/4 | Declared | The involution formula in [method](METHOD_NOTE.md) determines both transfer and the common private block. Choice independence is open. |
| Repeat A then B, continuing counts and no intermediate records | Supplied | [Rule](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/SPEC.md#which-clock-and-which-order). The original sealed journal supplies wiring, never additional detector ticks. |
| Shared colour axes and complete private tests | Calibrated apparatus assumed | [Private banks](data/read.json) predict unit recovery and the copied-colour control. |
| Four local settings, collecting all signs | Calibrated apparatus assumed | [Sign banks](data/local.json) give positions, odd weights and C at finite stops. |
| Exact reduction, unitarity, periodic continuation | Written derivation | [Method](METHOD_NOTE.md). Every finite stopping count within an available horizon follows. |
| Interference in three consecutive stops | Written derivation and finite check | [Independent proof](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/openwave/consensus/REVIEW04.md) and [receipt](RECEIPT.json). |

## Formal statements available

* [ReciprocalSeam.LocalReports.disagreement, path and enrolled](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/openwave/row_04/Local.lean#L8-L18) apply the real scalar identities to the real and imaginary parts separately. With the unit norm and unit squared sum proved above, p, q and r in `enrolled` are the three odd probabilities, r the unenrolled pair.
* [ReciprocalSeam.Persistence.scalar](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/research/registered_persistence/Persistence.lean#L20-L29) checks that a two-label block with the stated commutation relations is scalar. Here identical swaps on each colour give zero off-diagonals and identical diagonal entries directly.
* [ReciprocalSeam.Persistence.ages](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/research/registered_persistence/Persistence.lean#L74-L84) takes period two and the score C. Unitarity preserves C under a common step, and the alternating schedule repeats.

* [ReciprocalSeam.Window.terminal_signs and three_counts](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/openwave/consensus/Window.lean) verify the two quadratures and the three-stop bound. For the pure component of weight p use the bisectors of the pre- and post-contact population axes. Their coefficients are √(1−T) and √T, since the dot product is 1−2T. The untouched holder participates in the next contact. The [numerical checks](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_window.py) include deterministic and intermediate transfers.

These are partial formal checks. Instantiation of the dynamics, physical readout, matrix reconstruction and the gate-to-Bloch correspondence lack an end-to-end formal proof. From the repository root with the project Lean environment available, run

    cd Lean
    v=../model/candidate_laws/reciprocal_seam_v4
    lake env lean -DwarningAsError=true "$v/openwave/row_04/Local.lean"
    lake env lean -DwarningAsError=true "$v/research/registered_persistence/Persistence.lean"
    lake env lean -DwarningAsError=true "$v/openwave/consensus/Window.lean"
