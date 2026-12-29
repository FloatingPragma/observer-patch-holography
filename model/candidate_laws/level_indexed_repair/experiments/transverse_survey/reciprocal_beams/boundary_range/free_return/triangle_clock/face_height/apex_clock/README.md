# Can observers 9 and 11 tell that the distance between them changed?

On bounded Level 202 openings 1502 and 1503, observers 9 and 11 exchanged requests after 47's 64 unsteered grants. Observer 9 used receipts from 18 to mark its clock. Observer 11 used receipts from 22. We switched one of the four original source grants within eight pairs of preparations per opening. Every paired switch gave the same round-trip reading in each direction, both when the respondent answered at its first eligible mark and when it waited two more marks. Every enrolled request and reply was resolved. [Enrollment and controls](PLAN.md) · [1502](readings-1502.json) · [1503](readings-1503.json)

The clock can distinguish a change in service. For example, on 1503 placement 10, waiting at 11 changed 9's return from 4 to 7 reference intervals. In the reciprocal call, waiting at 9 changed 11's return from 6 to 9. Switching the source to placement 11 gave the very same four numbers. The experiment identifies the first change in the caller’s journal against its unanswered request. Even with a unique two-link connection via 2, attributing that change to the travel time of an identifiable carrier requires additional evidence.

## How much can the complete call records tell the two observers?

The two endpoints can pool the full local words from either direction, including the quiet and muted controls, both reply settings, bilateral ticket identities, absolute local counters and the local entries at which grants were admitted. For each of the eight paired switches, these records are identical at both endpoints. Even allowing a different arbitrary decoder for each opening, at most **8 of 16** equally weighted preparations can be classified by source parity from these records. Randomizing the decoder cannot raise its expected score. [Exact classes of indistinguishable records](local-comparisons.json)

| Records available to the decoder | Maximum correct of 16 on 1502 | Maximum correct of 16 on 1503 |
|---|---:|---:|
| Calls at 9 and 11 | 8 | 8 |
| Calls at 9 and 11 plus reference donors 18 and 22 | 16 | 12 |
| Calls at 9 and 11 plus their own records from source preparation and the 64 grants | 16 | 16 |

For each distinct record the bound counts the more frequent of its two source signs. These are exact ceilings on the registered equally weighted menu. The last two rows use additional records. In particular, observer 9 can distinguish the preparations from its past. Selecting a distance by that information would still need an independent test of the distance. The held calls rule out any separation change read solely from the two endpoints’ enrolled call records, including a clock hand updated deterministically from those records with the same starting hand. Finer phases at enrollment, prior memory and independently measured ranges remain distinct possibilities. [Reader](local_comparisons.py)

The [mean-volume test](mean_volume/README.md) shows how one comparison of average volumes can exclude these call books and 47’s six responses as simultaneous proper height and area rulers.

## What would establish a shorter range?

Three independently calibrated pairs of ranges to 13, 47 and 51 could establish the [mirrored face and the sign of the predicted change](../README.md). A clocked echo as its distance test needs a signal the two endpoints and intervening responders can identify, plus an independent bound on its residence at the visited stations in the caller’s units. Reciprocity, the propagation calibration and the stability of that face during the comparison must be established on the same histories. A constant transit time and varying service already reproduce all 96 trials on [Mario’s distinct three-relay mount](https://github.com/FloatingPragma/observer-patch-holography/blob/bcf7254bd1/model/candidate_laws/level_indexed_repair/experiments/transverse_survey/reciprocal_beams/return_clocks/TIMING.md).

Run `python3 -ISB read.py`, `python3 -ISB read.py --held` and `python3 -ISB local_comparisons.py`. To regenerate both acquisitions, run `acquire.py` with the simulator interpreter and `-IB`, first without arguments and then with `--held`.
