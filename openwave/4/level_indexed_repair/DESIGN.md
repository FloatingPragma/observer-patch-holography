# OW-04 · Registration design

[Proposed task and exact gates](registration.patch) · [Published test](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L106) · [Pinned experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/README.md) · [Input digests](PREREG.json)

The sole target is free persistence of one localized excitation on level-indexed repair. At a working station the operational test is an extra successful job. The model predicts that each working payment leaves the responding site quiet and makes its recipient eligible. [Specification, lines 7–33](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/SPEC.md#L7-L33) gives the visit rule. [Source](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/service.c#L79-L113) fixes the local count. [Proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L97-L127) makes the one-site prediction independent of the route.

The author-side test is a prospective **reproduction** of three dated archives. It has no held-out draws. None of the old runs was made under this proposed task. The independent component review, commitments and proof cover only the named scope. Keep task registration separate from changing the pin and requesting a mark.

| Gate | Comparison | Failure |
| --- | --- | --- |
| Opening | Reproduce 3,132 working receipts, 114 exits, 598 bracketed responses covering all 114 doors | Any missing door, wrong holding, wrong initial draw or funding |
| Free evolution | In the 38 releases every predicted contact occurs in order without a later grant | Any early termination, duplicate, split, wrong ordinal or inconsistent clock reading |
| Work | At the 103 priced cuts for starts 0 and 1, each worker can try one job before and one after a new grant | Any discrepancy with the unique free job at the 101 live cuts or any free job at the two terminal cuts |
| Controls | Rerun the two-grant and missing-receipt challenges, spend both at balance two, include all 40 preparation challenges | Any false positive or deviation from the specified records |
| Interpretation | Show why the measured local debit implies one job until absorption under the stated rule | A required intervention during flight, an unmeasured premise that assumes the reading or an imposed route |

The independent check can recompute the itinerary without the flight trace. It cannot turn a known count into an unseen prediction. A clean rerun after upstream registration must record the exact environment, every failure, the receipt and all differences. M10.5 is the next proposed number on the checked base. Recheck for collisions before use.

## Choice ledger

| Outcome-relevant choice | Prior use and alternative | A6 assessment |
| --- | --- | --- |
| Reserve and atomic payments | [Original queue and service](https://github.com/FloatingPragma/observer-patch-holography/blob/1e1aeb2340d8086e3e62f33cabb8d0579bbfa88e/model/candidate_laws/level_indexed_repair/DETAILS.md#L221-L232). Spending both instead makes a vacancy and two outgoing jobs. | Exact reserve value immaterial by the [capacity theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L74-L119). The reason for the family itself needs review. |
| One grant and one free job | [Priced copies](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/acquire.py#L30-L66) test actual work. No grant stays dark, two grants break the single track. | Smallest paid disturbance. The object is proposed explicitly. The award depends on accepting its operational persistence. |
| Four initial units, placement 1, whole Level 0, seed 5007 | [Signed exits](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/README.md) and [contact study](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/arrival/README.md). Earlier deposits can give immediate exit. | No distance threshold. Every admissible cleared hand and reserve in the theorem gives one track. Keep all trips and all known departures from 37. |
| Priority, traversal and stopping for probes | [Native copies](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/arrival/acquire.py#L42-L64) keep ordinary priority, reversing traversal and comparing uninterrupted books. | Only one payer is eligible at each live visit. Priority cannot split it. The probe is separate. The proof is independent of how the preparation selected the final hands. |

[Complete premise review](PREMISES.md) · [Known controls](CONTROLS.md)
