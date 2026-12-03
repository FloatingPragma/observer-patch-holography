# Integer charge transfer under completed primary repair

This is the completed-primary comparison. The current closed-cut replay separately follows the electrical records of one booked Level 202 release. [Current enclosing comparison](closed_cut/NATIVE_READOUT.md)

This test separates two claims about open row 1. The calibrated seven-level charge alphabet excludes sharp half-units by its spectrum. It does admit sharp thirds. Do completed primary services move any of those thirds between regions?

The [public criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion) asks for topology and indivisibility. The public M10 [pin and consumption rules](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/openwave/xperiments/m10_oph/research/m10_theory_canonical.md) concern Interval Echo. This local test concerns Reciprocal Seam. Its implementation is bound by the registered-write hash in the receipt. The local base is `1bfa1e8363f9a6066860cedea7c6b7b777059691` and the public OPH base consulted is `2d416b49ebfaa6d8cb43bc3e8fff8d90560e40dd`.

## Comparison fixed before the replay

An observer samples the calibrated charge before and after a completed primary contact. The two endpoints compare their paired readings in units of \(e/3\). Include all 49 ordered inputs, including vacancy, the two weak labels, the weak double and all three colour labels. Retain both strict-write alternatives and every quiet return. Test the complete primary operation, not the transient staged write and not the post-primary terminal service. No drive acts between the two readings.

The test rejects integer transfer if any native input and output with nonzero amplitude differ by a number of thirds not divisible by three at either endpoint. Compare a different quiet law using the same write and guard, followed by a complete swap whenever both inputs are singles. This law preserves the full charge alphabet, sharp load, reported contrast and total charge. It gives the meter a reachable fractional result to distinguish. Distinguishable code labels at equal load are the essential control.

The actual write and quiet return come from the registered implementation. The independent prediction uses a second description of completed service: leave both endpoint readings in place when the load contrast is less than two, otherwise distribute one upper and one lower component with equal weights. The comparison checks every nonzero probability, including total charge and differences at both endpoints. This setup does not select a successful input or fit a transfer amount.

| Choice | Origin and alternative | Deciding comparison |
| --- | --- | --- |
| Calibrated regional meter | The twelve signed port currents determine the seven-level charge meter in [the regional experiment](regional_moments.py). Half charges are absent by definition on this alphabet. | Keep its available colour thirds in both laws. Test transfer, not the spectrum alone. |
| Primary write and quiet branch | [Registered law](../../SPEC.md#material-repair-and-booked-measurements). The earlier [stability comparison](../row_04/REVIEW.md) identifies quiet whole-stock exchange as a distinct alternative. | Compare both laws on all inputs, with the same detector. |
| Endpoints and timing | The domain is any completed contact on the seven-level primary interface. Before/after effects use the same reference. | Exclude staged taps, supplied exchanges and post-primary terminal operations from the inference. |

## Finite results

The native operation gives endpoint changes \(-e,0,+e\) on every one of the 49 input columns. The quiet-return operator is the rank-47 projector on the quiet input space. The two strict columns each distribute one upper and one lower component with equal probability. Each allowed transition keeps the charge at each endpoint unchanged modulo \(e\), for either permitted quiet/strict record. The property holds for coherent inputs too: every nonzero supported transition preserves the charge class, so the completed maps preserve each sector of the regional class measurement. A boundary crossing contributes changes of opposite sign at its two endpoints. Internal contacts cancel in the sum. Composing contacts gives an integral change for every fixed union of measured ports on this primary domain, including regions with coloured spectators.

The comparison with quiet swaps gives fractional transfer in 12 of 49 inputs without changing any sharp load probabilities or total charge. With a red single at left and a weak upper at right, native primary service gives zero at both endpoints. The swap gives \(-e/3\) at left and \(+e/3\) at right, each with probability one. Both laws exclude sharp half charges by their common spectrum. This compares dynamically permitted transfers rather than rediscovering the set of meter labels. [All input and output probabilities](primary-charge-transport.json) · [Regional sum and composition lemmas](PrimaryChargeTransport.lean)

## What would settle row 1

Fix an independently calibrated enclosing measurement and a named formation with an original reference. Read its released excitation inside a closed boundary, outside that same boundary, and absent on the blank control. Hold fixed the source settings, receiver schedule and probe calibration. The inside/outside change must move the same unit, with the complementary record and all failures retained. Compare deformations that do not cross it. The decisive record is an integer **configuration** index of the released excitation, or a finite theorem proving that such a boundary index equals the measured charge on the registered released sector. The theorem or experiment must cover separated daughters, so two sharp half-charged daughters cannot pass as a single whole charge delocalized between two regions. If colour or additional degrees of freedom can leave that sector, supply the independent sector-preservation or confinement comparison before making a broader claim.

The existing instruments supply exact negatives for two shortcuts. On the isolated sphere, the 15-edge rim reads zero around the idle source, receiver and partner even though their separated charge readings sum to \(-e\). Its rim increments also stay fixed under tested source drives that change the two internal readings. The drive's own charge balance is outside that control. On the matched Level 202 split, placing the lower component at either output gives identical reduced data on all other stocks at release, so any effect confined to that rim has identical probabilities. Neither result excludes a boundary probe that couples to a distinct native field channel. The transfer pointer reads charge during a contact and changes winding when the initial charged donor is included in the cut, even though the final enclosed charge stays fixed. [Native sphere and journal replay](isolated_pair.json) · [Level 202 split and meter](regional-moments.json) · [Transfer-pointer deformation](boundary_transfer/README.md#which-topology-does-the-winding-measure)

The next bounded test is whether a registered exterior interaction distinguishes the two Level 202 charge placements at fixed total charge without inspecting the inside labels or copying the formation history. No repeat of the same exterior effects can distinguish those preparations. A supplied charge-to-flux channel would test sensitivity and would have its own construction. No full row verdict follows.

## Reproduce

From the repository root, run the three Python comparisons in the project environment and check the finite lemmas with the pinned Lean toolchain.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.primary_charge_transport --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.isolated_pair --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.regional_moments --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/PrimaryChargeTransport.lean)
~~~
