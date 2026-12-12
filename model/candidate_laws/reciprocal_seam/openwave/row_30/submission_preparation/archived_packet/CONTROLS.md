# Controls and falsifiers (gate G3)

These are retrospective controls taken from the row's receipts. A future task freezes them again, with the prior knowledge disclosed, before any confirmatory run ([TASK_DRAFT.md](TASK_DRAFT.md)).

## Each claim, its falsifying record and the executed control

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| The held signed frequency equals the forecast cone frequency | A signed clock interval disjoint from its finite forecast | All eight signed intervals overlap their forecasts. The computed spectral lines 45,999.9, 80,047.8, 157,816.4 and 122,432.9 (10⁻⁹ per exposure) lie inside every forecast and both signed intervals ([cell-readings.json](data/cell-readings.json), [row30-winding.json](data/row30-winding.json)). |
| The two branches have opposite signs relative to the parked reference | A signed interval that contains zero | All four lower-source intervals are negative and all four upper-source intervals positive, for example −80,124 to −79,960 and 79,967 to 80,131 at (1, 2). |
| The time reader's sign convention is fixed | The same-arm and quarter-turn references fail to give overlap 1 and i | Same-K arms at the longest wait: 33,554,432 bright X and 16,775,865 bright Y of 33,554,432. Quarter turn on the reference: 16,776,577 bright X and 33,554,432 bright Y. |
| The dimer clock reads π exposure per tick | A quarter-tick rate incompatible with π | 4,910,232 transfers in 33,554,432 give T ∈ [3.137469362, 3.143220694]. The 3π scale predicts 0.85355 against the measured 0.14634 and is rejected. |
| A localized stock travels | Released means within the 0.156-column radius of the quiet control | −8.97816 and +8.98428 against +0.00131. Computed means −8.97776, +8.9824 and 0. The current calibration forecasts a displacement of 8.94 to 9.13 columns. |
| The gap belongs to the relation at every winding | A held-out miss large against the leading-order error | Largest held-out relative miss 1.911 × 10⁻⁴ over seven windings at N = 384. |
| The array's spectrum carries over to the native sphere | Identical level counts and arrivals on the archived wiring | Levels below 40.57: 0 with congruent replacement mouths, 24 with all gateways and actual mouths, 44 on the archived enrollment. A second launch on the Level 1 sphere: 0 arrivals of 524,288 on the archived enrollment, 357,687 with all gateways rebooked ([port-graph.json](data/port-graph.json)). The array result does not carry over unchanged. |
| A field signal is no material arrival | A distant field change that tracks the neutral daughter | On a six-site Level 202 face the neutral and vacant-target arms give identical distant field readings; the charged branch changes the distant seam reading by +e/9 after one face step while both distant ports stay vacant ([FIELD_TAG_CONTROL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_30/FIELD_TAG_CONTROL.md)). |

## (a) The changed-law control on the row's own object

The law's own ordinary primary service, applied to the same neutral stock and read by the same column detectors, leaves the stock in place: mean column +0.00131, computed 0. Under the continuous exposure the same stock travels about nine columns. On a prepared Level 202 face, ordinary settled repair gives zero free temporal advance at all three tested spatial settings: the translation contrasts for m = 0, 1, 2 are exactly 1, 1/2 + i√3/2 and −1/2 + i√3/2 at release and after one and four waits ([flux-release.json](data/flux-release.json)). A finite theorem covers every fixed settled seam set: a completed ordinary repair is the identity on settled material ([SettledMatter.lean](../../model/candidate_laws/reciprocal_seam/openwave/row_30/SettledMatter.lean), `sweep_quiet`, `unread_field_preserves_matter`). Equal frequencies at rest and at a nonzero momentum on one branch exclude a Klein-Gordon identification with c > 0 (`flat_excludes_positive_slope`). The face experiment stands on a different construction from the array: the earlier Level 202 material archive, a commissioned cyclic translation and an ideal analyser. Its result is not added to the array's result.

A changed-law control that keeps the array and changes the rule so that the relation's form changes was not run. The alternative readings that the records cannot separate are reported under (c).

## (b) Planted effects the instrument detects

- The quarter-turn reference plants a phase i on the reference arm; O's Y quadrature reads it in full.
- The translation reader identifies a unique index for every held setting, including the transverse offsets ±2.
- On the face, the charged arms lose their translation fringe after one or four waits (contrast 0, 0 of 6 matched arms) and recover it when four inverse field steps precede the read (6 of 6). This is a positive control on the analyser.
- The package's [headline.py](headline.py) rejects five changed inputs: a 3π clock, a 9-column drift planted in the ordinary quiet control, one changed coefficient of the valley polynomial, a temporal advance planted on the neutral mode m = 1, and an upper-branch clock record replaced by the lower branch.

## (c) Gates that are identities and can only pass

- The ordinary quiet control cannot move the stock: the registered primary service is quiet on a single neutral stock among vacancies. The control tests the reader and the implementation.
- The zero temporal advance on the face follows from the settlement theorem on every fixed settled seam set. The face experiment checks the implementation and the analyser.
- The gap vanishes at η = 0 and the valley exists exactly when 3 divides N. Both are identities of the period.
- The agreement of the held clocks with the forecasts compares two computations on one Hamiltonian: the forecast uses the measured current and translation banks, the clock uses draws from the same spectrum. It tests the instruments' faithfulness. It does not test the law.
- The gapless two-dimensional reading returns the same frequencies as the gapped one-dimensional reading on every held setting. That alternative returns the same answer ([caution 7.39](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#739-do-not-offer-a-control-that-returns-the-same-answer)). It is a result against the gap claim at this scope.

## (d) Intervals, selection and power

- Every count in [cell-readings.json](data/cell-readings.json) is a seeded draw from an outcome law that the research code computes exactly from the 24-port Hamiltonian: 2^25 draws per bank on a 2^32 cumulative grid, each bank seeded by the SHA-256 of its name. The computed values carry the claim.
- 270 registered marginals within a Bonferroni allocation for up to 320 give simultaneous coverage of at least 99%. The current and quarter-tick banks use Clopper-Pearson limits; the other bounded readings use Hoeffding limits with the grid uncertainty. The resulting mean radius is 0.156 column, against a separation of about nine columns.
- No bank is dropped. The coarse-window failures enter the phase intervals: 586 and 523, 2,259 and 2,216, 8,972 and 8,967, 731 and 734 per branch pair.
- The port-graph arrivals use 524,288 launches per bank with a simultaneous 99% radius of 0.002525 across four banks, beside a forecast error bound below 0.006979.
- The winding fits are exact computations on the spectral map, with no sampling. No numeric rejection threshold for the held-out misses was written before that test.
