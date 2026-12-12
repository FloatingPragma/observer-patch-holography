# Row 04 · independent audit, 8 December 2026

**Local grade: Demonstrated.** Under the registered completed primary service of Reciprocal Seam, which returns every stock pair that contains a load-one stock unchanged, and the source-free field step, which writes no stock, a load-one, charge −e single formed by a native strict repair and identified by a flux herald (weight 1/2 per outcome) keeps its rank-one local stock state Q at its address after every finite sequence of such services, with arbitrary retained references. The declared quiet branch carries this persistence, together with the ternary strict-descent rule and the no-write rule applied to the addressed charge reading. It holds for every load-one stock. It is not shown under the registered whole-stock exchange or under the continuous contrast and exchange generator H = Σ[8(n_a − n_b)² + (I − S^E)/2], which is commissioned beside the registered services and used for row 13. Under that generator a single next to a vacancy is at home with probability cos²(t/2) at exposure t.

**Filing: HOLD.** Beyond the filing gates G1 and G7, which the package names, a platform review can hold two points against full credit: the declared quiet branch carries the persistence (item 1 below), and the choice ledger for the addressed charge reading is open (item 2). The grade stands on the completed primary service and the field step as the free evolution claimed for this row (item 3). The [review](REVIEW.md) in this folder is written by the session that produced the package. This record is the independent audit.

## What holds

The audit reran the package's checks:

| Check | Exit | Result |
| --- | --- | --- |
| [`headline.py`](headline.py), run from a copy with `-B -E -P` | 0 | Reproduces the saved headline: 147 native columns, four heralds, 98 peer matrix units |
| `python3 -I -B headline.py`, the documented command | 1 | SymPy sits in the user site only on the audit machine. An environment matter, see Replay |
| [`manifest.py`](manifest.py) | 0 | All 39 listed hashes verified |
| [`check.py`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/check.py), verify mode | 0 | Verified |
| [`acquire.mjs`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/acquire.mjs) on a Collider clone, verify mode | 0 | Collider receipt reproduced byte for byte |
| [`QuietSelector.lean`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/QuietSelector.lean) | 0 | Axioms: `propext` only |
| [`RankOnePersistence.lean`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/RankOnePersistence.lean) | 0 | Axioms: `propext`, `Classical.choice`, `Quot.sound`. No `sorry` |
| [`test_persistence_apparatus.py`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/test_persistence_apparatus.py) | 0 | 4 passed. No pytest covers `full_local_state` or the quiet selector |

The audit recomputed the following from [`data/instrument.json`](data/instrument.json) alone, with no import from the package:

- **Column content.** Of the 147 native columns, the 2 strict repair columns (0,6) and (6,0) carry the formation. The other 145 are the identity or a plain swap: 47 identity repair, 49 identity withhold, 7 identity exchange and 42 swap exchange columns. The primary repair returns all 45 stock pairs that contain a load-one stock unchanged. On 47 of 49 inputs repair equals withhold.
- **Isometry.** W†W = I₄₉ holds exactly on the 55-by-49 repair map. The 47 identity columns are distinct unit vectors, and each of the 2 strict columns has four terms of amplitude ±1/2 on disjoint output words (55 = 47 + 8).
- **Heralds.** Four, each of weight 1/2. In each the charged end's conditional state is the projector Q on stock line 5. The unread endpoint has rank 2.
- **Controls.** Full exchange gives acceptance 0 at the original owner for every distinct peer and 1 for the identical peer. Withhold gives 0 at both endpoints. The half exchange, rebuilt from the native exchange columns, gives 1/2. Its inverse returns 1 on a coherent pair and 1/2 after an unread location read.
- **Rank-one lemma.** With random references of dimension 1 to 13 the joint state is Q ⊗ ρ_R with deviation 0. A rank-two event does not fix the local state: two states that pass it with certainty differ by 0.31.
- **Condition on an operation.** Every Kraus operator has to map span{|5⟩} ⊗ H_ref into itself. A stock-controlled unitary keeps acceptance 1.0, and a partial swap at θ = 0.3 gives 0.915. The 14 native charged-input columns, which are the identity, discharge the condition on blank collar input.
- **Every load-one stock.** A coherent weak superposition (|4⟩ − i|5⟩)/√2 is unchanged by the repair columns for every peer, within 2 × 10⁻¹⁶. The persistence does not depend on the rank-one object.
- **Failure controls of the replay.** A mutation run on `evaluate` rejects every changed column with "Native law mismatch", including a sign flip that preserves Q and a neutral colour swap that never touches the charged single. The control tests conformance to the declared law.

## What fits

Consistent with the sources the audit read, and not rebuilt independently:

- **The cited rule sources**, read at their commits. The rule of 28 October 2026 (`fed8e95b9`, lines 278 to 303) admits a repair only at load gap two, and its manifest rejects particle fields. The proposition of 26 November 2026 (`2ed8644d6`, lines 563 to 605) makes repair the identity on the quotient when nothing is enabled. Both predate Reciprocal Seam and mention no persistence.
- **The rank-one argument.** Given the sharp no-write rule it fixes the complete local state, whatever quantum phase or implementation sits behind the sharp support. For this object it settles the earlier open item that idempotence and recoverability of the complete channel were not fixed.
- **The lines of the [choice ledger](PREMISES.md)** for the ternary alphabet (18 November 2026), strict descent at load gap two, the no-write rule at the level of the quotient, the herald (both outcomes kept, weight 1/2 each, fixed before any outcome) and the field-only operations at their stated scope.
- **The prior counts** 414, 367, 304 and 74, 39, 39 are confirmed as values in the bound JSON receipts. They are not reacquired and they share a producer branch. The package discloses both.
- **The M10.3 and M10.4 decisions.** Their target-informed pieces, the coupling 8 and the eleven writes, are absent from this implication.

## Not yet shown

1. **A state of the candidate in which the property is absent.** Under the claimed class nothing acts on the object: the registered primary service returns every stock pair that contains a load-one stock unchanged, and the field step writes no stock. The withhold control removes the object and leaves the property. The full and half exchange controls are inserted maps, and no operation in the claimed class moves or spreads the single. [Section 6 of the submission guidelines](../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#6-the-form-of-every-test) reads a property that holds in every state the candidate can hold as the verdict `declared` and withholds it from a row award, unless a state of the candidate lacks the property or the claim is narrowed. The [solution sheet](../../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_04.md) carries the quiet restoration as "declared".
2. **That the addressed charge belongs to the protected readings independently of row 04.** The no-write rule excludes an exchange of a charged and a neutral single only with that membership. The electric readings entered the law on 3 December 2026 in commit `161baf823`, which also edits the row 04 record and adds [`flux_phase.py`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/flux_phase.py). On the aggregates that the earlier design protects, an exchange of equal stocks preserves all of them ([solution sheet, premises](../../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_04.md#the-premises), [selector record](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/QUIET_SELECTOR.md)). The [release certificate](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/RELEASE_CERTIFICATE.md) records that the work which registered quiet restoration also discusses pair persistence. A6 for this step is OPEN.
3. **One definition of free evolution for one candidate.** The [registered specification](../../../model/candidate_laws/reciprocal_seam/SPEC.md) has the completed primary service, the booked whole-stock exchange (coupling 8, exposure π) and the field step. The continuous generator named above is the generator of the [joined-seam prototype](../../../model/experiments/joined_seam/README.md); its many-body exposure is commissioned beside the registered services and used for row 13. On an isolated seam it gives a single next to a vacancy the home probability cos²(t/2), which is 0 at exposure π. The [row record](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/README.md) reports spreading of a formed pair's weak-down stock under free exchange exposures on the Collider.
4. **Premarked and refused-collar inputs.** The receipt covers blank collar inputs.
5. **A computed half-exchange acceptance in the replay.** [`headline.py`](headline.py) line 157 carries the value 1/2 as a literal. `check.py` computes it.
6. **An audit of an exact outgoing version.** This record covers the evidence of the package. The filing gates G1 (terms before the run) and G7 (one candidate, pin decision) are open, as the package states.

## What would show it

1. The heralded single run under the registered whole-stock exchange (coupling 8, exposure π) and under the continuous generator, with what persists reported. The alternative is the narrowed scope with the verdict `declared`.
2. A dated record that fixes the membership of the addressed charge in the protected readings without the row 04 target, or a proof that the protected readings contain every calibrated observable.
3. An owner decision. With the completed primary service alone as free evolution, row 13 stands on a sibling construction. With the continuous generator included, row 04 is rerun under it.
4. Premarked and refused-collar columns added to `acquire.mjs` and `check.py`.
5. The check of `check.py` line 261 added to `headline.py`.
6. An independent audit bound to the manifest and the wording of the version that is filed (G6), after the G1 registration and the G7 pin decision.

## Replay

From the repository root:

```sh
python3 -I -B openwave/4/charged_single/headline.py
python3 -I -B openwave/4/charged_single/manifest.py
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/check.py
node model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/acquire.mjs --ldc ../large-defect-collider
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/QuietSelector.lean)
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/RankOnePersistence.lean)
```

Platform notes:

- `python3 -I -B headline.py` needs SymPy in the interpreter's own site-packages. Where SymPy sits in the user site only, the command exits 1. With the interpreter of the repository's virtual environment ([setup](../../../REPRODUCE.md)), `.venv/bin/python -B` on the same file passes.
- The manifest binds the files of this folder as they stand, this record included, and the proposal text [`PR.md`](../PR.md) beside the folder, together with the research sources they rest on. `manifest.py` verifies it with the standard library alone.
- [`quiet_selector.py --verify`](../../../model/candidate_laws/reciprocal_seam/openwave/row_04/quiet_selector.py) needs the mounted run archive. The audit did not run it. It lies outside the package.
- The audit read rows 12 and 13 only as far as the question of free evolution needs.
