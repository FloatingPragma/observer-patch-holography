# Can a native birth or a later exchange reach the compact mode?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

**Row 2 is open on Reciprocal Seam.** The held-out 1,021.62 keV reading applies to a compact mode with exchange energy 3. An inward transfer and a local selection produce that mode. For the archived, untouched gateway launches, its weight is exactly zero at birth and stays zero during the homogeneous exchange used to weigh it. [Weighing and release records](../defect_comparison/electron_decision/ow02.json) · [Full audit](result.json)

## Which records were checked?

| Observer records | Comparisons | Result |
| --- | ---: | --- |
| Level 13 indexed strict births | 43,806 births, both endpoints | Zero overlap at every forming port |
| Level 202 indexed strict births | 578,136 births, both endpoints | Zero overlap at every forming port |
| Level 202 native terminal comparisons from the reporting core | 2,438,364 bookings, including 164,966 originating from formed stocks and 74,141 with a third receiver | Every launched and received address used its actual gateway port. Its compact weight is zero on the local projector. |
| All three-mouth layouts of the twelve-port cell | 220 layouts and 13,200 layout and proper-chart comparisons | Every projector annihilates its three gateway ports. Proper charts preserve overlap when the mouth layout is carried along. |

The terminal audit reads the original source and receiver addresses and both reciprocal slots. It checks the signed chart map against the actual receiving port. A formation contributes once to the catalogue count and twice to the endpoint comparison. The complete Level 202 material audit includes 1,155,860 formed reporting endpoints and 577,724 births with both endpoints reporting. The catalogue includes a separately indexed source population, including supplemental births. [Replay and bound inputs](measure.py)

## Every later exchange on the weighed apparatus

The occupied weak-upper reference reduces the homogeneous exchange with one marked lower stock to a position generator. Inside a cell the generator is (H_c=(5I-A)/2), where (A) is the adjacency matrix of its thirty seams. Let (P) project onto the adjacency-minus-one vectors that vanish on all three gateway ports. The audit constructs (P) over exact integers with a common denominator. It checks (P^2=P), (P=P^*) and (H_cP=PH_c=3P).

Extend (P) by zero to all other cells. Each exterior exchange term is supported on the two incident gateway coordinates. Both of those coordinates are annihilated by the extended projector. Their exchange therefore commutes with (P), regardless of its strength. This also covers other cells' internal exchanges. The [checked extension and free-readout lemmas](https://github.com/muellerberndt/large-defect-collider/blob/a7e1a06289a113acb3152577dd0bd61d9bd6effa/science/compact_exchange_audit.lean) give the same conclusion for a calibrated compact detector. The commutation also holds if the exterior strengths are changed between exposures, while the internal thirty-seam exchange in the tested cell stays uniform. Hence (P) commutes with each exposure and with every finite product of such exposures. A gateway launch has (Ppsi=0), so a compact return detector has probability zero after any such sequence. A charge-position detector can still see an arrival inside the cell, since it also reads noncompact motion.

Native primary service on the formed singles restores their local material through the quiet branch. Native terminal service has a single booked outbound gateway and a return with code comparisons. The audit checks the full archived menu of that address movement. The invariance proof for all future exposures concerns the homogeneous exchange of the weighed mode. [Native law](../../../SPEC.md#material-repair-and-booked-measurements-inherited-from-v2) · [Quiet-service check on the same kinds of ports](../pair_inertia/PRIMARY.md)

## What changes the result?

An isolated internal exchange from the forming mouth to an adjacent interior port can change that weight. Of 3,300 directed mouth-to-neighbour contacts across the 220 layouts, 2,160 mix the two subspaces when run alone. Across the catalogue the registered inward target has exact compact weight (1/3). Multiplying by the (1/2) probability of the partner's upper signal gives acceptance (1/6) per original birth. The compact return is stable after the instrument stops. This identifies the operation that brings the original charge into the weighed mode. The existing anchor test therefore applies to the prepared compact excitation. A successful native route would have to provide an operation that changes the measured compact weight from zero on the same excitation, or a separate native energy measurement for the excitation that the law holds. [Inward-swap and selection experiment (archived apparatus source)](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/campaign-herald.html)

From RER, pass the collider data directory and the Level 202 material directory with the five authenticated arrays:

The 11 December replay used the electric release at radius 3,000. The native material byte hash in the receipt now matches those authenticated rows. All formation counts, gateway projectors and terminal readings agree with the [historical receipt](https://github.com/FloatingPragma/observer-patch-holography/blob/4c4c32036e6e25b85fb481e4239fa9c6c02055d7/model/candidate_laws/reciprocal_seam/openwave/row_02/compact_selection/result.json). The compact detector and layout tables come from [Collider revision 6522773](https://github.com/muellerberndt/large-defect-collider/tree/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data).

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.compact_selection.measure \
  --data /path/to/large-defect-collider/docs/LSS/data \
  --material /path/to/level202-r3000/material
```
