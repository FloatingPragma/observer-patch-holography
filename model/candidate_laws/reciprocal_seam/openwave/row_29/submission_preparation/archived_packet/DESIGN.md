# Row 29 design (gate G0)

**Local grade Partial. Filing verdict HOLD.** Every result in this package was computed before this design was written. The design records the experiments as they were run. It registers nothing and claims no prospective test ([caution 7.10](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#710-do-not-register-discoveries-retrospectively)).

## The criterion and its simplest test

Official requirement ([OW-29](../../model/evaluation/openwave_criteria.json), taken from [upstream `MODELS.md` at `d4fc3e40`](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L135)): "Recover Maxwell dynamics and measure transverse electromagnetic disturbances travelling at the limiting speed." Published simplest test, as the [acceptance review](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json) records it: "Maxwell recovered; transverse waves at c". Regime: dynamic. The official M10 mark is 🚧 on the pinned Interval Echo candidate.

| Clause of the simplest test | Named observers and their records | Observable computed from the records | Interpretation | Control |
| --- | --- | --- | --- | --- |
| Maxwell recovered | Receiving seams on the Level 1 sphere (5 → 21, 2 → 5) and on a Level 202 slice (1597173408 → 1597173411, 1597173328 → 1597173456). Each reads its own signed electric word on a booked loop and on a parked copy. On the Level 202 camera each open face integrates its six rim readings into a magnetic word. | Loop minus parked, per field step, through six free steps; the Gauss comparison of every owner; the second-order recurrence of the differences | A source-free field after the charge has returned | Reversed loop (sign flips at every seam and step); face update held off (zero at both remote seams) |
| Maxwell recovered, second instrument | Neutral stock readers at one translated corner of every open face (all six corner conventions) on the archived enrollment (188 faces) and on the rebooking of all 1,296 gateways (396 faces). Each records the endpoint of nine two-contact bookings, refusals included. | The two-contact operator P, the missing returns D, and the predicted magnetic readings at six free waits on a separate charged preparation | The neutral bookings measure the operator that the field update uses | The same prediction without the missing-return term |
| Transverse | Three seams on one registered star read seven whole-charge circuits | Reconstructed electric direction against the wave normal over 74 momenta of the regular screen | One transverse channel per momentum | Lean theorem that every divergence-free reading is one face mode; paired carriers and a three-arm opening as candidates for a second response |
| Travelling | Camera faces read a released rank-49 pulse; three fixed seams on faces 19, 30, 86 | First readings on 188 faces; rank of the three-receiver record; identification of 207 preparations | The pulse propagates and carries recoverable information | Thresholds 1, 1/3, 1/9; two-seam arrays; contrast errors up to 1/20 |
| At the limiting speed | The face 20 receiver and 18 others in the rank-49 race; neutral tags on the regular screen; observer A (owner 4095) and 24 reflectors on the Level 6 sphere of the [signal race](../../model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/README.md) | Group speed bound in the neutral range; directed tag speeds; arrival order at four detector floors; two-way times against the chain range | Whether one channel bounds all others on one clock | Alternate-appointment tags; planted anisotropy and shuffled labels in the race; 46 tripods against a Euclidean ruler |

## Candidate, domain and construction

Candidate: Reciprocal Seam, [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams), source revision `8c75dd3273f23d10492b805878f27eda9b87b2d2`. Archive: release `20261203-electric-seams-v1`, radius-7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The camera supplies 901 owners and 1,296 reciprocal gateways. Archive addresses identify the native wiring. The waves are fresh simulations on that wiring.

Three kinds of piece enter, and each result names which it uses.

- **Native records.** The archived wiring, the rank-49 birth at offsets 1557806150 and 1557806151 with its outward change of −3 electric thirds, and the enrolled seams. The seam rule E′ = E + Q′ − Q of strict writes and booked exchanges.
- **Declared construction.** The face chart and the field step. The specification says: "The step `h = 1/3`, the chart and one face step per journal round belong to the declared preparation." On the camera the chart is the set of six-seam faces on enrolled seams. On the regular screen it is the hexagonal dual chart. In the signal race it is the ring chart, the walk chart or the simple-face chart. The calendar of one field update per reference interval is declared with it.
- **Supplied preparations and commissioned apparatus.** The booked circuits, the three charge-balancing reference stations, the face openings, the rebooking of all gateways, the parked and phase references, the receiver seams, the detector floors and the port-zero hands with commissioned exposures.

## Supplied inputs

| Input | Kind | Where it enters |
| --- | --- | --- |
| Charge calibration (0, 1, 1, 1, 0, −3, −3) thirds of e | supplied calibration | Every electric reading |
| Face chart and step h = 1/3 | declared construction | Every field reading, the dispersion, the speed 1/2 |
| One field update per reference interval; one face step per committed record in the race | declared calendar | Every speed and every arrival order |
| Booked circuits, reference stations, openings, rebooking | supplied preparation | Every launch |
| Receiver seams, corner conventions, thresholds, carriers | commissioned apparatus | Every reading |
| Two-contact interval with equal gateway weights | setting of the range instrument | P, Σ, every speed in the neutral range |

## Falsifying outcomes

- A held magnetic reading on either opening that differs from the neutral prediction with the missing returns counted.
- A nonzero remote reading with the face update off, or a reversed loop that does not reverse every difference.
- A divergence-free reading on the regular screen at nonzero momentum outside the one face mode; a longitudinal fraction above R²/(24 − R²).
- Two preparations of the library with the same three-receiver record at threshold 1/9 after 140 updates.
- A tripod whose six first-arrival delays fit a Euclidean configuration with one scale.
- For the limiting speed: a channel faster than the wave on the stated calendar, or a released pulse that misses one function of range. Both occur, and the package reports them as results against the literal target.

## What was known before the runs

All results are retrospective. The face chart and the step entered the specification in commit [`161baf823`](https://github.com/FloatingPragma/observer-patch-holography/commit/161baf823dbdb809627b254cf5c2020964460dc2) on 3 December 2026 at 15:26 (+0700). The same paragraph says: "A transverse propagating mode, a continuum field calibration and the current exchanged with arbitrary driven terminal instruments each require separate tests." The first row 29 tests followed in commit [`47b582b`](https://github.com/FloatingPragma/observer-patch-holography/commit/47b582b263498cb32ce93d21c4b4f66e3b7183ac) nine minutes later. The neutral range and the held test ([`7f02bfc`](https://github.com/FloatingPragma/observer-patch-holography/commit/7f02bfcb9bbb2774495425f45883aae09d9729a0)) and the paired front ([`25ad397`](https://github.com/FloatingPragma/observer-patch-holography/commit/25ad39762265cc6f9a0e5139a5ba221058767b3d)) followed on the same day. The signal race states that its two detector floors, the simple-face chart, the further carriers and reception rules and the step on the walk chart were added after a first run, and that no file attests the order of its other choices ([race, order of the choices](../../model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/README.md#the-test)). The choices and their origins are in [PREMISES.md](PREMISES.md).
