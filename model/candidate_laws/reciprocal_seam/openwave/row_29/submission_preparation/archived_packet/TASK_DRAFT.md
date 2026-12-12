# Row 29 task draft (gate G1, unfiled)

**Unfiled draft. Local grade Partial. Filing verdict HOLD.** Nothing here is registered, pushed as a registration or filed upstream. Every result below is already known, so a later run under these terms is a reproduction and claims no prospective test ([caution 7.45](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#745-do-not-count-a-registration-that-precedes-a-known-replay)).

## Requested comparison

On Reciprocal Seam at the revision of [PIN.md](PIN.md), with the declared face chart, step h = 1/3 and calendar of one field update per reference interval: release a compensated charge pulse on the Level 202 camera, read it with the face, seam and neutral stock observers of [DESIGN.md](DESIGN.md), and compare the readings with the gates below.

## Gates

| Gate | Pass | Rejection |
| --- | --- | --- |
| Held magnetic readings | 0 disagreements in 1,128 readings on the 188-face opening and 2,376 on the 396-face opening, at each of six corner conventions | Any disagreement |
| Missing-return control | The reader without the term mispredicts at every corner on the 188-face opening | A corner where the direct reader agrees |
| Released pulse | First readings −1/9 at step 1 and +1/81 at step 2 on both charts; 0 with the curl off; sign flip on the reversed loop | Any other value |
| Camera reach | 103 of 188 faces by update 16 | Another count |
| Receivers | Rank 103 in 35 updates and 206 in 70; 207 of 207 identified at threshold 1/9 in 140 updates with minimum distance 18 | Lower rank or a tie |
| Transverse fraction | At most R²/(24 − R²) at all 74 momenta; largest 0.00123 percent | A larger fraction |
| Speeds | Limiting group speed squared 1/2; tags 3/4 and 9/16, alternate 3/16 and 9/64 | Other values |
| Ruler | 46 of 46 tripods incompatible with a Euclidean ruler at each floor | A compatible tripod |

## Inputs and controls

Inputs: the data files of this package, bound by [MANIFEST.sha256](MANIFEST.sha256), the release manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` and the research scripts named in [METHOD_NOTE.md](METHOD_NOTE.md). No random seed enters the field computations. Controls: the curl off, the reversed loop, the reader without missing returns, the thresholds 1, 1/3 and 1/9, and the five negative controls of `headline.py`.

## What a confirming run cannot establish

These gates reproduce known values. They do not test a second transverse response or a common limiting speed. Those need experiments E29-A and E29-B of the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_29.md#the-experiment), written and pushed before their runs.
