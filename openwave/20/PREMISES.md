# Premises and choice ledger

**Local grade Partial. Filing verdict HOLD.** This page lists the observer premises of the row 20 results and every choice the outcome turns on, with the test of [section 3 of the guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test). Dates and commits are those of this repository's history. A choice whose origin the record does not trace is OPEN.

## Premises of the chain

The [appearance sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_20.md) traces the row backwards through the theorem stack. The links this package uses, with the standing the scorecard supports:

| Link | Statement | Standing |
| --- | --- | --- |
| Whole units on closed cuts | Every closed cut reads the charge it encloses; gain one alone keeps every owner's comparison balanced ([`SeamField.lean`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean), [`SeamGain.lean`](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/SeamGain.lean) `cuts_agree_iff`) | proved on every finite owner graph; the seam rule itself is declared |
| A potential that two stations read | The two-terminal meter cancels every circulation and reads φ(u) − φ(v) ([camera record](../../model/candidate_laws/reciprocal_seam/openwave/row_20/CAMERA_VOLTAGE.md#reading-voltage-from-signed-contacts)) | proved on finite charts; measured on six specimens; the meter is declared |
| The potential acts on a second charge | A test charge reads the potential through its own record (field phase) | not yet shown ("Neither the field phase ... is established", scorecard note); register PR-161 Open ([premise test](../../model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/README.md)) |
| A range with three directions | An observer's own range on whose shells the flux of the closed cuts crosses an area growing as range squared | not yet shown; register PR-87 Open |
| Inverse square on such shells | `RadialFluxData.inverse_square` gives q/4πr² on shells of area 4πr² ([InverseSquareShellLaw.lean](../../Lean/Geometry/InverseSquareShellLaw.lean#L128)); integrating gives V(r) − V(R) = q(1/r − 1/R)/4π | proved, conditional on the shell premise above |
| Strength | A coupling derived from the mechanism | not yet shown; no strength is claimed |

## Choice ledger

| Piece and alternatives | What fixed it, with date and source | Effect on the row | Verdict |
| --- | --- | --- | --- |
| Seam gain g = 1; alternatives ½, 0, 2 | RER issues #733 and #740 (opened 2026-08-12) and `SeamChargeContinuity.lean` (`f57b0c8eb`, 2026-08-26), before Reciprocal Seam was registered (`df6f9356a`, 2026-12-01), as recorded in the [row 01 ledger](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md) | The voltage identity needs DE = ρ, which every g ≠ 1 breaks (proof; not run on the row 20 object) | forced (fixed independently, per the row 01 ledger) |
| Electric seam field itself | Adopted during row 01 work; the row 01 ledger records that an earlier requirement for the field is not yet shown | Without the field no potential is read | OPEN |
| Charge table (0, 1, 1, 1, 0, −3, −3) thirds of e, and the unit −e | Gauge paper's declared branch Q = T₃ + Y and the dated hypercharge table, per the row 01 ledger | Fixes the value of the elementary charge read by the source | declared premise; the row 01 ledger clears it for its class |
| Face step h = 1/3 and one field update per counted step | Declared preparation in the [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) | The voltage is invariant under the face step for every h (DC = 0); single-seam readings and the circulation depend on it | chosen (declared); the voltage does not turn on it |
| Face chart: every enrolled six-seam circuit opened | Declared by the camera experiment, `4a117cc6d`, 2026-12-03. With the full radius-7,904 face registry five enrolled faces meet the ten-seam rim and four give nonzero readings on the first kick ([camera record](../../model/candidate_laws/reciprocal_seam/openwave/row_20/CAMERA_VOLTAGE.md)) | Decides which circulations are stationary (34 of 37); the voltage does not depend on it | chosen (declared) |
| Unit weight on every seam (the graph Laplacian of the meter and of the shell potentials); alternatives: area or chord weights | Stated in the camera record ("Each seam has unit weight"), `4a117cc6d`, 2026-12-03; the electric term of the conserved quantity in the specification also carries unit seam weight. What fixed it with respect to row 20 is not recorded | Decides the shell profile of the potential and the forecasts | OPEN |
| Ruler: enrolled hops from the charged station; alternatives: port chords, first-receipt ranges, chain ranges, light ranges | Declared by the shell test, `4a117cc6d`, 2026-12-03 | Decides the inverse-distance outcome. On one cell the hop and chord readings already differ: (V₁ − V₂)/(V₂ − V₃) = 3 admits no A + B/d at the icosahedral chord lengths ([row record](../../model/candidate_laws/reciprocal_seam/openwave/row_20/README.md#port-chords-and-the-direct-tangent-chart)) | chosen (declared test setting); the scorecard requires independently surveyed distances |
| Fit hops 4 and 8; held hops 9 to 17 | `FIT_HOPS = (4, 8)` in `camera_shells.py`, `4a117cc6d`, 2026-12-03 | All nine held means exceed the forecast; another pair of fit hops gives other forecasts | chosen; what fixed it is not recorded: OPEN |
| Three held shells 9, 13, 17 (first, middle, last held) | Rule in `camera_shells.py`, added in `196e5bd58`, 2026-12-03, after the two-shell misses were on record | The bound 0.01578186 holds for these three shells | chosen after the two-shell result was known |
| Reference: three colour thirds rotated over the 52 stations of hop 18; alternatives: hop 10, radius-16 aperture | Declared by the shell test, `4a117cc6d` | With the alternatives the hop-9 excess is +0.009066 and +0.009781; the excess stays positive | chosen (declared); alternatives reported |
| Source: the rank-49 strict birth, negative unit at 1557806150 | Rule `native_source` in `camera_shells.py` (the strict gateway whose farther endpoint lies on the innermost camera ring), `4a117cc6d`. What was known when the rule was set is not recorded | Defines the object of the shell test | OPEN |
| Camera: radius 24 around address offset 1557806886 of the radius-7,904 release | Row 04 phase aperture, `bbbbdca96`, 2026-12-03 | Bounds the component at 894 stations and the boundary at hop 19 | fixed by another task (row 04) |
| Six specimens: lower-Z and upper-Z representatives at radii 2,582, 3,000 and 7,904 | Representative rule of the excitation catalogue (`measure.py`), added in `8ff653f58`, 2026-12-03 | The voltage identity holds on every specimen; the agreement does not turn on the selection | fixed by another task (catalogue) |
| Path bank: seed 200612, 4,096 paths | `terminal_voltage.py`, `4a117cc6d` / `196e5bd58` | Tests the sampler only | chosen; no outcome turns on it |
| Strength coupling | None in the record | No strength is claimed | n/a |

## Returning-row questions

Row 20 carries no maintainer decision; its official mark is 🚧 on Interval Echo ([assessment](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json)). The three M10.2 questions, at this package's scope:

- **What could falsify each result.** Listed in [CONTROLS.md](CONTROLS.md). The voltage gates are identities of the declared seam rule and meter. The shell test has a falsifying outcome, and the record holds it: the inverse-hop profile misses.
- **Coherence.** The results use sharp copies of each herald and exact classical seam values. No coherent amplitude enters the voltage or the shell potentials. The field phase on a charge, which would need a coherent extension of the face step, is not yet shown.
- **Separated-pair excess.** No energy is computed here, and the row 2 excess supplies no premise.

## Strongest case for ⚠️ from the published sentences

The voltage is fixed by charge placement, enrolled geometry and the declared unit seam weight once DE = ρ holds, so the potential clause rests on the declared Gauss constraint and a declared meter. The inverse-distance clause misses on the hop ruler and is untested on independently surveyed ranges. The strength is not derived. The row is on HOLD.
