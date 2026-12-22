# Finite lepton premises on the level-202 cut

All six archived collector pairs give a strictly positive lower bound on the additive two-quantum energy deficit. The smallest conservative rational bound is 0.820245 radians per registered two-contact word. This takes the largest independently measured donor upper endpoint and the smallest collector lower sum over both stations, then rounds them outward. Applying `ColdGraph.work_floor` to an additive balance gives that same minimum work input. It excludes a zero-work cold transition with two independent positive collector lines on these clocks. A collectively bound line or a different energy reference requires its own measurement. [Exact data check and witness integers](records.json) · [Finite implication](ObservedPremises.lean)

Across the 16 shortlisted donors, the active arm gives 424,629 resolved downhill marked events with two excited clear lines. All require positive work on the ground-aligned additive ruler. The rounded lower bound is 0.086191 radians per word. The two readout lines and the three prepared source rungs are bench labels. The inputs for `DaughterOrder.resolved_direction` and `DaughterOrder.forced_ranks` are direction-resolved same-event daughter rates for independently prepared roles. `ChargedRecoil.mass_from_recoil` takes physical momentum and a nonzero free-energy increment on the same free carrier under the mass-shell premise. The retained archive benches measure mark location, line and local clock gaps. [Charged record design](../lepton_search/SHORTLIST_HELD_ARRIVALS.md) · [Role assignment](../../../observer_metrology/electron_roles/DaughterOrder.lean) · [Recoil implication](../../../row_02/charged_recoil/ChargedRecoil.lean)

On nine prepared orbital delivery arms, every retained arrival keeps both terminal sectors clear. The stored simulated banks contribute 527,765,557,616,361 joint `00` arrivals across both stations and zero other tagwords. Each comparison preserves the sharp all-clear preparation, so the exact excess of these two tag readings over the two clear references vanishes. `CurrentAttachment.source_zero_all_linear_readers` gives zero response for any linear reader of that same two-label excess. The physical electric-current attachment requires identifying the emitted source and its coupling on the same arrival. [Outward records and sector calibration](../lepton_search/four_collectors/README.md) · [Finite current implication](../../../row_09/current_attachment/CurrentAttachment.lean)

## Which records erase the fringe?

Each of the four circuit tests compares the difference of joint final-positive and final-negative orbital rates per original start. `ExchangeSpectroscopy.signed_branches` retains the interference term, while `unread_branches` sums it away in the corresponding pooled sign readout. The archive appointment label is identical on both alternatives. Copying it leaves the circuit contrast unchanged. A separate physical pointer marks whether the orbital stayed or left at the first comparison. It gives zero contrast within either resolved path and zero across both. A complementary read of the intact pointer gives two equal and opposite joint contrasts. Sorting by that pointer's outcome retains the signed correlation. Pooling the two outcomes gives zero. [Registered circuit effects](../lepton_search/four_collectors/README.md) · [Exact annotation replay](check.py)

| Core row | Shared archived label or coherent run | Sharp pointer pooled or either path separately | Complementary pointer outcomes |
| ---: | ---: | ---: | ---: |
| 3,714,977 | 1/1,048,576 | 0 | ±1/2,097,152 |
| 6,298,743 | 1/262,144 | 0 | ±1/524,288 |
| 9,890,530 | 1/262,144 | 0 | ±1/524,288 |
| 9,899,527 | 1/524,288 | 0 | ±1/1,048,576 |

The passive label copy and the complementary pointer comparisons are exact extensions of the deposited circuit operators, with all failure weight retained. An inaccessible copy carrying orthogonal route information leaves the same pooled loss. A copy of a classical final outcome after the comparison changes neither previously recorded terminal rate. These statements concern a physical path meter on a prepared retained circuit.

## Neutrino phase

The four returns measure phase between a stay route and a circuit route of one prepared orbital. The separate seven-contact marked bridge measures transmitted quadrature of a prepared marked line. A native flavour oscillation premise needs a single emitted neutral product correlated with an independently identified production tag, the same product's flavour-sensitive absorption current, and transition probabilities at different calibrated flight lengths or energies on the same source and receiver family. The deposited 10M receipts lack that joint record and the three consecutive, common-time phase samples consumed by `FullSignShell.real_recurrence_bound`. That test excludes a real recurrence on a separate all-sign source. `Endpoint.oscillation_offset` establishes the invariance of differences under a common squared-mass shift once those differences describe the phase. [Matched bridge phase](../lepton_search/SHORTLIST_HELD_ARRIVALS.md#phase-comparison-on-the-matched-bridge) · [Endpoint identity](../../../observer_metrology/neutrino/Endpoint.lean) · [All-sign recurrence control](../../../row_09/full_sign_shell/README.md)

## Replay

From the RER checkout, use the frozen observer receipts.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.check
```

The Lean replay uses the RER `Lean` package and compiles the three local theorem imports to a temporary directory.

```sh
(
  cd Lean
  work=$(mktemp -d)
  research=../model/candidate_laws/mamenas_visser/openwave
  lake env lean -j1 -DwarningAsError=true --root=.. -o "$work/ColdGraph.olean" \
    "$research/row_11/decay_graph/ColdGraph.lean"
  lake env lean -j1 -DwarningAsError=true --root=.. -o "$work/CurrentAttachment.olean" \
    "$research/row_09/current_attachment/CurrentAttachment.lean"
  lake env lean -j1 -DwarningAsError=true --root=.. -o "$work/ExchangeSpectroscopy.olean" \
    "$research/row_02/rest_clock_closure/ExchangeSpectroscopy.lean"
  module_path=$(lake env printenv LEAN_PATH)
  lake env env LEAN_PATH="$work:$module_path" lean -j1 -DwarningAsError=true --root=.. \
    "$research/row_11/large_slice/lean_lepton_evidence/ObservedPremises.lean"
)
```
