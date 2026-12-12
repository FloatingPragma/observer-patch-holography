# Design (G0): row 21, Lorentz covariance, on Reciprocal Seam

**Local grade Partial. Filing verdict HOLD.** This design describes known results. Every result named here was computed before this package was assembled. Nothing here is a preregistration, and no result here is a prospective prediction (caution 7.10).

## Row and candidate

- Official requirement ([OW-21](../../model/evaluation/openwave_criteria.json)): "Establish Lorentz covariance without a preferred inertial frame, including contraction of boosted states and an operational signal-speed bound." Upstream source of the clause: [MODELS.md at `d4fc3e40`, line 125](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L125).
- Published simplest test ([assessment](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json), row 21; [simplest-test table](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md#simplest-test-per-criterion)): "Lorentz-invariant action, no preferred frame; boosted states contract, c-limited". Regime: dynamic.
- Candidate: Reciprocal Seam, [`model/candidate_laws/reciprocal_seam/`](../../model/candidate_laws/reciprocal_seam/SPEC.md). The official M10 pin is Interval Echo, a different candidate ([PIN.md](PIN.md)).
- Row record: [row 21 README](../../model/candidate_laws/reciprocal_seam/openwave/row_21/README.md), [appearance sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_21.md), [signal race](../../model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/README.md), [shared order](../../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order/README.md).

## Clauses of the simplest test

| Clause | Observable on records | Interpretation | Control |
| --- | --- | --- | --- |
| Lorentz-invariant action | Exact finite action of the one-cell field with measured sources ([action replay](../../model/candidate_laws/reciprocal_seam/openwave/row_21/action_replay.py)) | Field-sector stationarity at fixed recorded sources | None that changes the action; the action theorem takes current and charge as data |
| No preferred frame | C1: waveform held at seven receiving lines against two time assignments with the same ruler. C2: causal comparisons of 19 recorded events under two frame descriptions | A frame with Lorentz time assignment predicts the held records; a common time assignment does not | C1: common time at the measured moving origin. C2: a Galilean change of frame (in the replay) |
| Boosted states contract | No record of a freely moving material body | Not yet shown | Not run |
| c-limited | C4: two-way times of three channels against range. C6: detection probability outside an owner-distance cone. C1: first arrival of a sharp circulation | Several bounds on stated constructions; no common limiting speed | C4: planted anisotropy, shuffled bearings and labels. C6: withheld tag |

## Results by construction

The results stand on different constructions (caution 7.21). They are never added up. Each line names the observers, the records they hold and which of the four kinds of input it uses: a native record of the law, a supplied preparation, a commissioned apparatus or a declared construction.

| Id | Construction | Observers and their records | Inputs by kind | Result |
| --- | --- | --- | --- | --- |
| C1 | Periodic planar screen of period N built from the measured Level 202 face stencil, face step h = 1/3 | Seven receiving lines; each held face reads its own two release copies with a two-sample analyzer | Native record: the measured stencil and the range form Q. Declared construction: periodic repetition, field calendar. Supplied preparation: integer circulations, stationary wave pair with b² = rl | At N = 512 the limiting boost predicts the held waveform within 0.0161 (bound 0.0312); the measured finite phase chart within 0.01338 (bound 0.03738); the common time at the measured origin misses by 0.89894 |
| C2 | Supplied nonplanar chart of observer 0's 19-event version-four interval | Observer 0 (owner 1597151118) and owner 1597151106; credited journal ancestry | Native record: credited order from the archived journals. Declared construction: chart coordinates, z = 40 | Two frame descriptions at velocity ±3/5 keep all 81 causal and 90 spacelike comparisons and reverse the coordinate-time order of two first updates (+225/4 to −225/4) |
| C3 | Smooth chamber spacetime for the 379-event credited union | Observer 0 and owners 1597151106, 1597151119, 1597151113 at local version 8 | Native record: the credited union (976 direct edges). Declared construction: chamber geometry, time 9/8 per rank | All 71,631 pairs classified with strict margins in 2+1 and 3+1; an antichain excludes an ultrastatic complete spatial line or circle, also after positive conformal rescaling |
| C4 | Complete Level 6 sphere, seed 2026120113, every gateway enrolled and the registered enrollment | Observer A (owner 4095) and 24 reflectors, each on its own hand | Native record: wiring, journals. Declared construction: face chart, calendar of one face step per record, carrier. Commissioned: booked launches | With every gateway enrolled the released field pulse at its envelope peak is one function of the chain range (27.42 records per unit, mean misfit 0.70 percent); on the registered enrollment the outcome depends on the declared chart |
| C5 | Commissioned copies at the two mouths of the rank-43 gateway | Stations 1597151117 and 1597151114, each with its own chip | Native record: the mouths and words of both cuts. Commissioned apparatus: hands, openings, analyzers | The transported clock reads its active exposure at reunion (1.042969 to 1.051546), as the parked duty-matched clock does; uniform radar legs predict 31.812528 to 31.842070 |
| C6 | Neutral one-stock sector with bond strengths at most one | Every receiving region at owner distance at least r from the source owners | Commissioned apparatus: continuous one-stock exposure. Native record: the 64-owner aperture | The chance of any arrival outside a cone of half an owner hop per exposure is bounded by an infimum over μ of exp(−2μr + t sinh μ) |
| C7 | Rank-43 contact on the two Level 202 cuts | Sender 1597151117, receiver 1597151114, observer 0's journal | Native record: the strict repair, the electric bytes, the journal. Supplied preparation: substitutions. Commissioned: late-write controller. Declared: face step on four faces | The repair transfers one electric unit; 384, 381 and 363 of 903 event pairs answer three different journal questions; neither endpoint has a terminal hand |
| C8 | Rank-10 birth with three incoming flux preparations | Source and receiver ends with the calibrated charge pointer | Native record: the birth. Supplied preparation: reference charges, face circulation. Booked: full exchange | 932 ordinary services per arm leave the charge at its source; the booked exchange moves one unit; the late face record is 71e/243 |

## Supplied inputs

- The face step h = 1/3, the face chart and one face step per journal round ([SPEC, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams): "belong to the declared preparation").
- C1: periodic repetition with translation symmetry, the field calendar, integer circulation preparations at scale max(2^24, 2N²), the stationary reference wave with b² = rl, the windings, the held harmonics (weights 2/3 and 1/3, phases 0.31 and 0.91 radians).
- C2: the 2+1 coordinates and the nonplanar lift z = 40 of [order-geometry.json](data/order-geometry.json); the two velocities.
- C3: the chamber geometry and its topology, assigned for the existence proof.
- C4: the ring, simple-face and walk charts, the calendar, the carrier of 16 records with window 8, detector floors, the stations of the ruler reader.
- C5 and C6: every hand, opening, analyzer, neutral preparation and the continuous exposure.
- C7 and C8: substitution controls, late-write controller, reference charges, booked exchanges, the field step on four faces.

## Falsifying outcomes

- C1: a maximum waveform error at period 512 above the stored bound; a common-time assignment that predicts the held waveform as well as the Lorentz assignment; an error that does not fall with the period.
- C2: a frame description that changes the sign of one interval or the direction of one recorded comparison.
- C3: a pair whose coordinate-time difference and distance bounds fail to separate timelike from spacelike; a 1+1 ordering that realizes all three demanded adjacencies.
- C4: a sixth harmonic of F above the random level at the declared carrier on the control sphere; J not at twice the first-receipt range.
- C5: a transported reunion reading inside the uniform-leg forecast.
- C6: a computed shell probability above the analytic ceiling.
- C7: an existing-address offer that changes the receiver catalogue; a face recurrence that differs from the receiver readings.

## What was known before the runs

All results are retrospective. The phase-frame experiment was written to measure Lorentz boosts (commit `5d5162593`, 4 December 2026, "Trace the rank-43 signal and measure Lorentz boosts with free field clocks"), so its preparations and clock convention were chosen with this row in view. The signal race states its predictions "as written before the Level 6 race" and adds: "No file attests that order." The detector floors, the simple-face chart, the further carriers and the walk-chart step were added after a first run ([signal race, order of the choices](../../model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/README.md#the-test)). No result here was registered before its run.
