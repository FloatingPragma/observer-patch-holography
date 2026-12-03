# Method note · Row 1

$$
G(v)=DE(v)-\rho(v),\qquad D\Delta E=\Delta\rho,\qquad
\Phi_R=\sum_{e\in\partial R}s_{R,e}E_e.
$$

**Scope**: Exact observer comparisons on a balanced finite chart through strict repair, booked full exchange, native face circulation and completed undriven quiet contacts. The reported lepton replay has one booked crossing and two quiet contacts. The acquisition supplies a balanced exterior reference and terminal meter settings. The same-spectrum comparison uses a separate four-site material preparation. Additional driven interactions, generic multi-unit relaxation and unrestricted release are outside this calculation.

## Finite derivation

| Step | What observers compare | Law, check and formal implication |
| --- | --- | --- |
| Signed link and source charge | Opposite outward readings at the two ends of a seam, with material charge fixed by a separate port calibration | The [electric seam rule](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) implements the reciprocal sign and current. The [native electric replay](https://github.com/FloatingPragma/observer-patch-holography/blob/0db5840217abe863e8afdc28a643a13f00183b2e/model/candidate_laws/reciprocal_seam/openwave/row_01/lepton_cut.py) builds the cuts from the signed pointers and checks the enclosed calibrated sums. |
| Balance survives | Changes in outward flux and material charge at both ends of each supported transition | The [exact finite support receipt](data/primary-charge-transport.json) covers all 49 ordered primary inputs. The [charge-sector replay](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/charge_sector.py) checks the electrical lift, full swaps and chart. [Lean `gaussResidual_step` and `gaussResidual_prefix`](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/ChargeSector.lean#L35) · [Lean `preserves_budget` for face circulation](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean#L8) |
| Cut and deformation | Sum the signed readings. The two sides of each internal seam cancel. The lepton acquisition compares paired boundaries of three and four seams at each stop | [Lean `balanced_cut_eq_charge` and `calibrated_prefix_excludes_half`](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/ChargeSector.lean#L71) · [Lean `deformation`](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/closed_cut/ClosedCut.lean#L51) |
| Whole unit on a matched coloured background | Compare the same regional readings across the two heralds. Away from the held partner the difference is $-e$ if the marked stock is inside and zero otherwise | The [release support replay](data/charge-sector.json) checks 240 paired words and 5,160 common branches. The [paired-marker argument](../../model/candidate_laws/reciprocal_seam/openwave/row_01/CHARGE_SECTOR.md#the-same-difference-survives-coloured-spectators) gives the finite induction. [Lean `one_marker_cut` and `disjoint_cuts_one_marker`](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/ChargeSector.lean#L107) give the cut implication from that support. |

The charge-sector replay uses exact rational values. Each branch is checked separately, so its half probability and the mean of a mixture cannot be read as a sharp half charge. The support argument also preserves the balanced sector for coherent sums of supported branches. The cut headline concerns sharp joint outcomes. It requires no coherence across the two heralds.

## Controls

The half-flux control gives $(-e/2,-e/2)$ on two disjoint stops, with opposite local balance discrepancies. It checks detector sensitivity. At the separate coloured preparation, native repair produces regional excesses $(-e,0,0,0)$ on the charged branch. A changed four-site interaction preserves the total charge and stock alphabet but produces $(0,-e/3,-e/3,-e/3)$ with the same material charge meters. These are deficits relative to a charged background. The control supplies no claim of independently propagating fractional particles or a native electric split. The deposited simulated counts are draws from the corresponding exact branch probabilities of $1/2$. [Changed interaction and meter](../../model/candidate_laws/reciprocal_seam/openwave/row_01/fragmentation/README.md) · [Lean history and residue control](https://github.com/FloatingPragma/observer-patch-holography/blob/047a2e7ace6927210652b8a63a3d618319c0081c/model/candidate_laws/reciprocal_seam/openwave/row_01/fragmentation/Fragmentation.lean)

## Replay

From the repository root with the project Python environment:

```sh
row=model/candidate_laws/reciprocal_seam/openwave/row_01
python -B "$row/submission_preparation/replay.py"
python -B "$row/submission_preparation/replay.py" --lean
```

The full replay authenticates the booked source if passed `--material /path/to/versioned-v3-material`. Use the [historical certificate and evidence revision](PIN.md). The small offline headline script uses the Python standard library alone. It checks even the individual reciprocal signs of all deposited cut receipts. The full script builds new outputs from the candidate's own branch rules and verifies the evidence-file digests. [Source and archive bindings](PIN.md)
