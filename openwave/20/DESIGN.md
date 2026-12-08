# Design and interpretation (G0)

**Local grade Partial. Filing verdict HOLD.** This page records the design of the row 20 measurements on Reciprocal Seam as the research record holds them. Every result below was computed before this package was written. All results are retrospective, and nothing here is a prospective registration.

## Criterion and candidate

The official requirement, as the [scorecard](../../model/evaluation/openwave_criteria.json) records it for OW-20: "Measure an inverse-distance far-field potential sourced by one elementary electric charge. A strength claim also needs α derived from the mechanism." The published simplest test, as the [assessment](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json) quotes it: "far-field 1/r potential at charge e; the strength (α) credited only when it follows from the model's own mechanism, never fitted". Regime: static. [Upstream criterion, pinned](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L124)

Candidate: Reciprocal Seam, [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams), with the electric seam rule E′(a,b) = E(a,b) + Q(a)′ − Q(a), the source-free face step B′ = B − hCᵀE, E′ = E + hCB′ at the declared h = 1/3, and release `20261203-electric-seams-v1`. Domain: finite source components of one radius-24 camera on the Level 202 radius-7,904 settlement, and six catalogue specimens on the radius-2,582, 3,000 and 7,904 settlements. The official M10 pin is a different candidate ([PIN.md](PIN.md)).

## Clauses of the simplest test

| Clause | Observers and their records | Observable from those records | Interpretation | Control |
| --- | --- | --- | --- | --- |
| A potential sourced by a charge | On each of six catalogue specimens: the third receiver u and the forming partner v, holding the signed seam readings of their component on two matched sharp copies (upper and lower herald) | V_uv = (Dᵀψ)ᵀE, the declared two-terminal meter with weights from the enrolled geometry, at 0, 1, 3 and 8 free field updates after the outward swap; and the sum of signed readings along 4,096 loop-erased random paths from u to v | The voltage of the delivered charge between two stations | Closed route against open hop on the 901-owner camera; the immediate inverse; a neutral launch; the single-path reading that changes with each update |
| One elementary charge | The source station of a strict birth reads its stock: the lower weak stock at −3 thirds of e, the declared unit | The charge difference of the two sharp heralds: +3 thirds at the source, −3 at the forming partner | One elementary charge e | Gauss on every closed cut ([row 01 ledger](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md)) |
| Inverse distance | On the 894-station component of the rank-49 strict birth: the charged station 1557806150 (voltage reference), all stations on enrolled-hop shells 4 and 8 (fit) and 9 to 17 (held) | The grounded potential averaged over each shell and over 52 matched preparations that rotate three colour thirds over the 52 stations at hop 18 (a mean over preparations); the three-shell meter with signed weights −9/26, 1, −17/26 on shells 9, 13 and 17 applied to the mean signed seam readings | A test of V = A + B/r on the enrolled-hop ruler | A layered graph with an exact A + B/r profile passes the same test under both source signs ([test_camera_shells.py](../../model/candidate_laws/reciprocal_seam/openwave/row_20/test_camera_shells.py)) |
| Far field | None: the camera component reaches hop 33, its nearest boundary is 19 hops from the source, and no observer holds an independently surveyed range | No test | Not yet shown | None run |
| Strength α | None | No test | No strength is claimed | None run |

## The four kinds of input

- **Native records**: the archived Level 202 gateways, service ranks and strict births of release `20261203-electric-seams-v1` (radius-24 camera of [phase-aperture.json](../../model/candidate_laws/reciprocal_seam/openwave/row_04/phase-aperture.json); terminal records of the excitation catalogue).
- **Supplied preparations**: the sharp herald of each strict birth (both outcomes kept on matched copies), the charge-balancing colour references (two or three per specimen; three colour thirds rotated over the 52 stations of hop 18 on the shell test), the vacant receiver, and the choice of the six catalogue representatives.
- **Commissioned apparatus**: the two-terminal meter and its weights, the loop-erased path sampler (seed 200612, 4,096 paths per specimen), the booked outward swap and its immediate inverse used as interventions, the opened faces, and the three-shell meter.
- **Declared construction**: the face chart of enrolled six-seam circuits, the step h = 1/3, one field update per counted step, unit weight on every seam, the enrolled-hop ruler, the fit hops 4 and 8, the reference hop 18 and the shell average.

A counted field update is a step of the declared face step. It is no elapsed time of any observer, and no clock reading enters these results.

## What the law contributes

The seam rule with gain one and the face step keep DE − ρ fixed ([specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)). Given that, the meter reads V_uv = ψᵀDE = φ(u) − φ(v), where φ solves the unit-weight graph Poisson equation for the actual charges. Every circulating field cancels from this read. The voltage is therefore fixed by the charge placement, the enrolled geometry and the declared seam weight. The free field updates change single-seam and single-path readings and leave the voltage unchanged; that invariance follows from DC = 0. The profile of the potential on shells is a property of the enrolled graph under the unit seam weight. Section 6 of the [guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#6-the-form-of-every-test) reads such a property as fixed by the declared parts.

## Falsifying outcomes

- A calibrated voltage that differs from its charge-placement forecast at any counted update, on any specimen.
- An immediate inverse that does not restore the prebooking voltage.
- A closed route that reads a nonzero voltage, or an open hop and its reverse that do not read opposite values.
- On the shell test, a three-shell contrast of zero within the stated bound, which would admit an A + B/r profile on hops 9, 13 and 17. The recorded outcome is the opposite: every A + B/r misses at least one of the three held means by more than 0.01578186 whole-charge potential units.
- For a future physical test: shells of an observer's own range on which the crossing count does not grow as range squared, or held shells that miss 1/R.

## What was known before the runs

The scripts and receipts entered the repository on 3 December 2026. Commit `4a117cc6d` added the camera, route, terminal and shell experiments with the fit hops 4 and 8 and the reference hop 18. Commit `196e5bd58` added the three-shell contrast on hops 9, 13 and 17 and the archived-return comparison, with the two-shell forecast misses already on record. The record holds no registration of any of these settings before the results that use them. The six specimens come from the excitation catalogue and the radius-24 camera from the row 04 work of the same date. All results were known when this package was written, and every number in it is a retrospective reproduction.
