# OW-04 · Registration design

[Proposed task and exact gates](registration.patch) · [Published test](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L106) · [Pinned experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/free_persistence/README.md) · [Input digests](PREREG.json)

## What the row requires

[OpenWave’s simplest test, L106](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L106) ([dynamic, L61](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L61))

> the particle state persists in free evolution

[Maintainer’s reply on #783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) · [Published rule, L98](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L98)

> Where a test names a mechanism or a route, neither is required: another route to the row's reading is read by the same bar, and a result on the named one keeps the credit it has.

- **Reading.** Each worker counts its own receipts. Matching a debit to the next receipt lets workers follow a single localized ability to pay for a job. A stopped copy tests who can do that job.
- **Mechanism or route.** None is waived. The proposed particle state is this moving response. Its interpretation as a particle remains a question for review.
- **Outcome.** After one launch, the response must survive every free transfer until collection, at one worker or in one pending payment. No further grant or probe may sustain the flight. No minimum lifetime is inferred.

The published comparisons distinguish free persistence from an equilibrium calculation. They also show why the choice of service and preparation matters here.

| Published cell | Mark | Excerpt |
| --- | --- | --- |
| [M4 · L168](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L168) | ⚠️ | “fragile under perturbation” |
| [M5 · L213](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L213) | ✅ | “persists in free dynamics at N = 64” |
| [M7 · L303](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L303) | ⚠️ | “persistence fails in ~2 periods” |
| [M10 · L440](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L440) | ⚠️ | “The record pattern was chosen knowing this row's criterion.” |
| [M12 · L484](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L484) | ✅ | “a unit-degree texture keeps its core in free evolution after two 2% kicks” |
| [M13 · L528](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L528) | ✅ | “without both stabilizers it collapses” |

## Proposed reproduction

The sole target is free persistence of one localized excitation on level-indexed repair. At a working station the operational test is an extra successful job. On an opening cleared to one unit per worker, launch one extra unit. Until collection, each payment to another worker leaves the sender quiet and makes that recipient eligible. [Specification, lines 7–33](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/SPEC.md#L7-L33) gives the visit rule. [Source](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/service.c#L79-L113) fixes the local count. [Proof](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L97-L127) makes the one-site prediction independent of the route.

The author-side test is a prospective **reproduction** of five known archives. The two added archives test local service on a separate empty preparation. It has no held-out draws. None of the old runs was made under this proposed task. The independent component review, commitments and proof cover only the named scope. Keep task registration separate from changing the pin and requesting a mark.

| Gate | Comparison | Failure |
| --- | --- | --- |
| Opening | Reproduce 3,132 working receipts, 114 exits, 598 bracketed responses covering all 114 doors | Any missing door, wrong holding, wrong initial draw or funding |
| [Batch test](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/free_persistence/batches/PLAN.md) | All 38 workers, three hands, two priorities, two traversals and four grant schedules. Require 3, 3, 2 and 3 issues in order for 4, 2 then 2, 3 and 3 then 1. | An ordinary peer issues, the two traversals differ, a control misses its predicted response or the 114 reconstructed doors fail to predict any journey |
| Free evolution | In the 38 releases every predicted contact occurs in order without a later grant | Any early termination, duplicate, split, wrong ordinal or inconsistent clock reading |
| Work | At the 103 priced cuts for starts 0 and 1, each worker can try one job before and one after a new grant | Any discrepancy with the unique free job at the 101 live cuts or any free job at the two terminal cuts |
| Controls | Rerun the two-grant and missing-receipt challenges, spend both at balance two, include all 40 preparation challenges | Any false positive or deviation from the specified records |
| Interpretation | Show why the measured local debit implies one job until absorption under the stated rule | A required intervention during flight, an unmeasured premise that assumes the reading or an imposed route |

The independent check can recompute the itinerary without the flight trace. It cannot turn a known count into an unseen prediction. A clean rerun after upstream registration must record the exact environment, every failure, the receipt and all differences. M10.5 is the next proposed number on the checked base. Recheck for collisions before use.

## Choice ledger

| Outcome-relevant choice | Prior use and alternative | A6 assessment |
| --- | --- | --- |
| Reserve and atomic payments | [Original queue and service](https://github.com/FloatingPragma/observer-patch-holography/blob/1e1aeb2340d8086e3e62f33cabb8d0579bbfa88e/model/candidate_laws/level_indexed_repair/DETAILS.md#L221-L232). Spending both instead makes a vacancy and two outgoing jobs. | Exact reserve value immaterial by the [capacity theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L74-L119). The reason for the family itself needs review. |
| Empty starts and all three ready doors | [Three then one](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/free_persistence/batches/README.md) tests the same local policy at every hand. The hand-zero rival passes four and two then two. | The bills identify the response with no reserve premise given a fixed worker, balance and hand policy. This retrospective design cannot establish why the service was chosen. |
| One grant and one free job | [Priced copies](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/acquire.py#L30-L66) test actual work. No grant stays dark, two grants break the single track. | Smallest paid disturbance. The object is proposed explicitly. The award depends on accepting its operational persistence. |
| Four initial units, placement 1, whole Level 0, seed 5007 | [Signed exits](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/README.md) and [contact study](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/arrival/README.md). Earlier deposits can give immediate exit. | No distance threshold. Every admissible cleared hand and reserve in the theorem gives one track. Keep all trips and all known departures from 37. |
| Priority, traversal and stopping for probes | [Native copies](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/arrival/acquire.py#L42-L64) keep ordinary priority, reversing traversal and comparing uninterrupted books. | Only one payer is eligible at each live visit. Priority cannot split it. The probe is separate. The proof is independent of how the preparation selected the final hands. |

[Complete premise review](PREMISES.md) · [Known controls](CONTROLS.md)
