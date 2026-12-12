# OpenWave row 4 · Particle stability

**The row's current package is the complete local state of the charged single ([PR.md](PR.md), [charged_single/](charged_single/AUDIT.md)): local grade Demonstrated on the registered primary service, filing on HOLD.** The rest of this README records the earlier material and electric packet, which graded Partial.

**Reciprocal Seam earns local partial credit. The filing verdict is HOLD.** The archived packet verifies persistence of a particular weak pair on the material repair. The electric release adds charge-location and joint phase comparisons on a different instrument. Both are retrospective. OpenWave currently awards partial credit to Interval Echo on its own two-load preparation. [Official M10 cell](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L438) · [Candidate history and data digests](PIN.md) · [Filing checklist](CHECKLIST.md)

## What observers can establish

| Preparation and observer | Result that closes on that construction | Evidence |
| --- | --- | --- |
| Archived material release. Two neighbours compare aligned weak signs after ordinary services. | The source and quiet return preserve their original singlet through four later contacts across the two ends of each of 21 birth seams. The exact singlet probabilities are 1 for native return, ¼ for quiet randomization, and 0 for phase reversal. The simulated native panel gives 8,064 opposite signs in 8,064 draws. | [Material method and Lean proofs](METHOD_NOTE.md#material-release) · [Archived native camera](data/material-camera.json.gz) · [Offline counts](headline.py) |
| Electric release. Camera station 1557806886 collects the local electric comparisons of its enrolled neighbours. | Across 24 sharp replicas per birth it locates both possible charge addresses at all 37 strict births. Six birth seams retain a phase detector using only their endpoints and forming link after extending the surveyed camera by two rings. | [Source readings](../../model/candidate_laws/reciprocal_seam/openwave/row_04/persistence-source.json) · [Incident-face acquisition and finite implication](../../model/candidate_laws/reciprocal_seam/openwave/row_04/PERSISTENCE.md) |
| Electric release. At six catalogue deliveries the receiver and held partner make a joint weak-sign and field comparison on commissioned coherent copies. | After free field updates, the exact probability for opposite X signs is 1 with the phase intact, 0 after phase reversal, and ½ after an unread record of the charge location. Withholding a required field register gives ½ on each of those three preparations. | [Electric method](METHOD_NOTE.md#electric-release) · [Full six-delivery record](../../model/candidate_laws/reciprocal_seam/openwave/row_04/recovery-meter.json) |

The official test asks whether the prepared particle persists in free evolution. The measurements establish particular localized or recoverable configurations. To claim the whole row, the model must identify which measured signature defines its nominated particle and account for the quiet service that preserves it independently of the persistence target. A changed quiet device can keep the sharp records and erase the phase. Even complete phase recovery on a finite chart can require a detector extending far beyond the two original sites. A particle at rest can meet the published test. [Official simplest test](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L104) · [Scientific audit and changed-service comparisons](../../model/candidate_laws/reciprocal_seam/openwave/row_04/REVIEW.md) · [Current beginner explanation](https://floatingpragma.ai/experiments/reciprocal-seam-row-4.html#electric-persistence)

## Reproduce both results

From the repository root, verify the packet files and electric inputs, then replay the archived material counts and the electric detectors. The electric modules use the [model test environment](../../model/requirements-tests.txt). The two checksum lists are read from different directories as shown.

```sh
(cd openwave/4 && LC_ALL=C shasum -a 256 -c SHA256SUMS)
LC_ALL=C shasum -a 256 -c openwave/4/ELECTRIC_SHA256SUMS
python3 -I -B openwave/4/material_camera.py
python3 -I -B openwave/4/headline.py
row=model.candidate_laws.reciprocal_seam.openwave.row_04
for study in persistence_source persistence_proof persistence_apparatus recovery_aperture recovery_meter; do
  python3 -B -O -W error -m "$row.$study" --verify || exit 1
done
```

The 119 KiB material camera contains the native sharp contacts used to select the 21 historical pairs. Its checker reconstructs the cohort offline. The second material command checks the seeded outcome counts and confidence bound against the deposited receipts. The former bulk download returned HTTP 403 during this review. The original full replay was also verified from a hash-matching archived copy. [Material custody and replay](METHOD_NOTE.md#material-replay)

The historical [cover draft](PR_DRAFT.md#archived-material-cover) and [confirmation design](TASK_DRAFT.md#archived-material-design) document the material preparation. The [current component review](REVIEW.md) identifies the evidence, the unresolved scientific questions and the prospective steps that remain before an outgoing row can be cleared.
