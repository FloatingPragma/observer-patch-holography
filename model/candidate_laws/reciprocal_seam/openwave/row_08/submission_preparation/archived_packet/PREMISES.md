# Row 8 premises and choice ledger

Local grade Partial. Filing verdict HOLD. This file applies the forced-or-chosen test of
[section 3 of the submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test) to every
piece the outcome turns on. R8 stands for
[`model/candidate_laws/reciprocal_seam/openwave/row_08/`](../../model/candidate_laws/reciprocal_seam/openwave/row_08/README.md).
Dates and commits come from the history of this repository. All row 8 results entered together in commit `a53421ee4`
of 4 December 2026, so every line below was known when the results were written.

## Premise chain on the observers' records

The chain follows the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_08.md#the-chain).

| Link | Premise and observers | Status | Source |
| --- | --- | --- | --- |
| 1 | The double and vacancy owners read conjugate weak charge excesses on the declared reference | Measured (exact executable check) on the weak defect; physical species open (PR-178) | [R8 NATIVE_CHANNEL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/NATIVE_CHANNEL.md) |
| 2 | Both readings clear in one ordinary contact with probability 1/2 | Measured: 161 of 302 sphere contacts, 20 of 37 camera contacts | [Paper fragment, `sec:rs-pair`](../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L100) · [R8 CONTACT_SURVEY.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/CONTACT_SURVEY.md) |
| 3 | The moved unit is a field record (Gauss law of the seams) | Proved | [`prop:rs-gauss`](../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L334) · [`ReciprocalSeam.SeamField.preserves_budget`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean#L8) |
| 4 | Field evolution on the face chart with step h = 1/3 | Declared | [SPEC.md, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) |
| 5 | Remote owner 1557806886 weighs the outgoing pulse from seven readings | Measured: 35/408; nonclearing branch dark | [R8 RADIATIVE_READOUT.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/RADIATIVE_READOUT.md) |
| 6 | Field-energy balance of a hopping current | Proved; its use here assumes a declared correspondence between the law's face update and the scaled Ampère update | [`OPH.TemporalMaxwellEvolution.energy_balance`](../../Lean/Screen/TemporalMaxwellEvolution.lean#L226) · [`OPH.PortChargeMinimalCoupling.hopping_work_energy`](../../Lean/Geometry/PortChargeMinimalCoupling.lean#L561) |
| 7 | Material meter on the contact: 65/2 to 1, a decrease of 63/2 exchange units | Measured; the per-load offset cancels | [native-channel.json](data/native-channel.json) · [`work_difference_invariant`](../../model/candidate_laws/reciprocal_seam/openwave/row_02/native_mass_identifiability/NativeMassIdentifiability.lean#L38) |
| 8 | One ledger joins the material meter and the field (the seam field weights matter alternatives, PR-161) | **Open.** With the registered material operations alone, matter records are the same for every sharp incident word | [Seam field on matter](../../model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/README.md) |
| 9 | Field quanta with two helicities and a bound pair with spin (PR-188, PR-53, PR-47, PR-95) | **Open** | [Solution sheet, link 9](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_08.md#the-chain) |

## Choice ledger

| # | Piece and alternatives | What fixed it, with date and source | Effect on the row | Verdict and A6 finding |
| --- | --- | --- | --- | --- |
| 1 | The rank-49 contact (vacancy 1557806150, double 1557806151) among the strict contacts of the camera | Selected in the row 30 collective-response experiment, commit `ca2b0d085` of 3 December 2026, which hard-codes the camera centre 1557806886 and three faces. That commit carries no row 8 file. The rule that selected this contact and these faces is not recorded. | The clearing event and a remote signal hold on 17 of the 20 archived clearings across all 37 camera contacts, so the qualitative claim does not turn on this contact. The value 35/408 belongs to this aperture. | Fixed by another row's task before the row 8 records. Its selection rule is untraced: **OPEN** on origin, not deciding for the qualitative claim. |
| 2 | The two-single reference (upper weak single at the former double, lower weak single at the former vacancy). Alternatives: any of the 49² sharp references, or the complete matter vacuum | First recorded with the results in commit `a53421ee4` of 4 December 2026. The record selects it by an exhaustive classification whose criterion is "opposite unit excesses and positive probability of restoring the full reference in one ordinary service" ([R8 NATIVE_CHANNEL.md, line 17](../../model/candidate_laws/reciprocal_seam/openwave/row_08/NATIVE_CHANNEL.md#L17)). | Deciding. Only this reference and its spatial reverse give conjugate excesses that clear. Against the complete matter vacuum the absolute pair of the record returns with probability 0. | **Chosen** with the row's target in view: the selection criterion contains the target (caution 7.36). **A6 FAIL** for a full-credit request; consistent with the Partial grade. What would clear it: a record that fixes the reference without the restoration criterion. |
| 3 | Curl-free initial field (k = 0). Alternatives: added circulation k = −1, +1 | Row 30 collective-response preparation, commit `ca2b0d085` of 3 December 2026: zero curl gives "a quiet baseline even with the charges present" ([row 30 record](../../model/candidate_laws/reciprocal_seam/openwave/row_30/COLLECTIVE_RESPONSE.md)). | Deciding for the energy value: k = −1, 0, +1 give 0, 35/408, 35/102 on the clearing branch. Not deciding for the event. | Fixed independently by another task's stated requirement. The dependence is reported, and the cell claims no conversion energy. Passes at the stated scope. |
| 4 | Face chart (three hexagons, 16 seams) | Row 30 wiring, commit `ca2b0d085` of 3 December 2026. The specification makes the chart part of the declared preparation ([SPEC.md, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)). | R = 169/204 and 35/408 belong to this chart. A chart with further independent cycles needs its own account of stationary circulation. | Declared construction. The reason for these three faces is not recorded: **OPEN** on origin. |
| 5 | Field step h = 1/3. Alternatives: any stable step h < 2/3 | Used in the row 30 code of 3 December 2026 (commit `ca2b0d085`). At commit `161baf823` the specification leaves the step to the declared preparation; the value h = 1/3 enters the specification in commit `b9a1a5f7f` of 8 December 2026. | The packet energy (1 − R)/2 contains no h. The arrival tick, the seven readings and the decoder depend on h. | Declared. Not deciding for the energy headline. |
| 6 | Remote seam 1557806886 to 1557806887 | Centre of the row 30 camera, commit `ca2b0d085`. Selection reason not recorded. | Any seam whose six-difference map is invertible returns the complete-aperture energy; this one has determinant −68/3486784401. | Not deciding for the energy. Origin untraced: **OPEN**, without effect on the headline. |
| 7 | Strict write with electric current: two terms of probability 1/2, flux shift +e or 0 | Specification of 3 December 2026, commit `161baf823` "Make electric comparisons part of Reciprocal Seam", which carries row 01 and row 04 files and no row 8 file ([SPEC.md line 31](../../model/candidate_laws/reciprocal_seam/SPEC.md#L31)). | Deciding: it is the event itself. | Law of the candidate. The commit carries no row 8 file. Whether the annihilation target informed the current write is not recorded: **OPEN**. |
| 8 | Material meter coupling 8 in H = 8(n_L − n_R)² + ½(I − S) | `KAPPA = 8` in the joined-seam prototype ([`model/experiments/joined_seam/replay.py`](../../model/experiments/joined_seam/replay.py), commit `4f0dc0847` of 1 December 2026) and in [`particles/colour_binding.py`](../../model/candidate_laws/reciprocal_seam/particles/colour_binding.py) (commit `d75e36b9b` of 3 December 2026), from which the row 8 meter imports it. The earlier origin of the value is not traced in the committed records. | Sets the numbers 65/2, 1 and 63/2. Not deciding for any row 8 claim: the ledger joining the two meters is open, and no conversion energy is claimed. | Inherited, origin before 1 December 2026 untraced: **OPEN**. Not deciding at the stated scope. |
| 9 | Lead of three enrolled stations and the appointment at 74 beat periods | Lead: twice the least-address enrolled neighbour outside the active faces. Appointment: nearest integer to 1/(1 − 17/√297) from the lead spectrum. Both in commit `a53421ee4`. | The joint probability 0.499985433 at 74T; 0.251349413 at 37T. | Experimental design by a stated rule that maximizes arrival at the contact, written with the results. It belongs in the cell text ([section 3](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test)). |
| 10 | Camera receiver nomination: greatest dual-graph distance from the incident faces, ties by stored face address; 2⁻²⁴ e bins; ticks 0 to 64 | Commit `a53421ee4`. The record states that the rule does not consult the wave amplitude. | Sets 14 of 20 (and 23 of 27). The primary claim uses the far calorimeter of the rank-49 aperture. | Detector design, written with the results. Not deciding for the primary claim. |
| 11 | Release seeds 2026120113 (complete spheres) and 2026120202 (Level 202) | Release `20261203-electric-seams-v1` | The archived draws 161 of 302 and 20 of 37 | Native records of the release, not chosen for row 8. Passes. |
| 12 | Balanced eight-stock guide and its heralds (control experiment) | [Balanced conjugates](../../model/candidate_laws/reciprocal_seam/particles/standard_model/BALANCED_CONJUGATES.md), commit `d75e36b9b` of 3 December 2026 | Supplies the control that local signal loss differs from return to the reference. | Supplied preparation for a control. Not deciding for the primary claim. |

## Returning-row questions

Row 8 has no earlier M10 decision. At OpenWave
[`a592cc6`](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md) the M10
column scores Interval Echo, and row 8 is 🚧 there. The M10.2 questions read here as follows. Possible falsifiers are
in [CONTROLS.md](CONTROLS.md). Coherence: the restoration probability and the archive census use sharp branch
statistics; the conjugation identity with collar phase −1 uses coherent amplitudes. The separated-pair excess: the
material meter reads 16 exchange units of pair energy above the two single switches added to the reference. No row 8
claim uses it. The M10.3 and M10.4 question "what fixed the piece the outcome turns on" is answered line by line
above. Line 2 fails A6. Lines 1, 4, 6 and 7 are open on origin; line 6 has no effect on the headline.

## The strongest case for ⚠️

From the published sentences: the reference that makes the excesses conjugate and lets them clear is selected by the
restoration criterion (line 2), so it answers to this row. The field pulse has an energy set by the incoming
circulation, and the absolute field meter rises by 25/102 at the clearing contact, so a conversion of material rest
energy into radiation is not yet shown. A booked exchange reproduces the entire field record. The
positronium follow-on has no test. Each point alone holds the row below full credit, and the package requests none.
