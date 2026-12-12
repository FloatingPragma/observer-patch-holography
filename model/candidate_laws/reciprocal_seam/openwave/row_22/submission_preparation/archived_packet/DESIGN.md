# Row 22 design (gate G0)

**Local grade Partial. Filing verdict HOLD.** Every result in this package was computed before this design was written. The design records what the research records hold and how each reading was taken. It is no prospective registration (caution 7.10).

## Criterion and simplest test

| Source | Text |
| --- | --- |
| Official criterion, local copy [`OW-22`](../../model/evaluation/openwave_criteria.json) | "Measure a linear confining potential between identified colour charges and recover a string tension near 1 GeV/fm." |
| Published simplest test, [OpenWave `MODELS.md` at `4daf459`](https://github.com/openwave-labs/openwave/blob/4daf45964667ed6e8e0ebf7dd6001c7aa7581166/MODELS.md#simplest-test-per-criterion), as recorded in [`assessment.json`](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json) | "linear inter-charge potential, ~1 GeV/fm (Cornell)" |
| Regime | static |
| Official M10 mark at OpenWave `a592cc61` | 🚧 on Interval Echo, a different candidate ([`assessment.json`](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json)) |

The clauses read from that text: (1) identified colour charges; (2) a potential between them, recorded against their separation; (3) linear growth; (4) confinement, a colour-dependent cost; (5) a string tension near 1 GeV/fm. [CLAUSES.md](CLAUSES.md) assesses each.

## Candidate and domain

The candidate is Reciprocal Seam, [`model/candidate_laws/reciprocal_seam/`](../../model/candidate_laws/reciprocal_seam/SPEC.md). The domain is the radius-24 camera around one archived booking of Level 202 run `level202-r7904`, release `20261203-electric-seams-v1`, run manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The camera holds 901 owners, 1,149 enrolled seams, 147 refused seams and 192 enrolled hexagonal faces. The colour-sector comparison uses a separate three-cell chamber of 92 seams cut around the same booking. The colour-relabelling test uses the complete Level 2 sphere, seed 2026120113, electric shot 0.

## Observers, records and observables

| Claim | Observers | Records they hold | Observable computed from the records | Interpretation | Control |
| --- | --- | --- | --- | --- | --- |
| Booked one-third transfer | The facing mouths of rows 48006004 (donor) and 48006002 (home) | Signed seam readings in thirds of the electric unit: 0, then 1 after the booking, 0 after its inverse | The signed opening current | Archived native record | Inverse booking restores 0 |
| Separation work at fixed endpoints | The two booking owners on every booked seam and the enrolled face and seam stations | Pre-booking seam reading, incident face readings, terminal field readings on two matched copies | Field-contrast budget $U(\Delta E,\Delta B)$ and the sum of local payments | Field budget in squared-third units; no energy calibration | Parked copy with every later booking withheld |
| Least attainable budget | Same | Same, over every finite program of forward face updates and full bookings | Exact infimum $\min_z \lVert P(j+z)\rVert^2/2$ | Proved lower bound, approached by finite programs | Each chosen pulse reversed |
| Charge-only cost at equal journal separation | Donor and receiver owners | Signed field differences on matched preparations | Effective resistance $R(s,t)=\min_{Df=q}\sum_e f_e^2$, bounded under any exterior extension | Charge-only comparison field | Wired lower and open upper Rayleigh bounds |
| Colour dependence of electric work | The owners on each booked seam of five Level 2 paths | Seam-flux record after every step | Work and budget for each of nine colour words | Colour-blind reader | Proof `run_class`; 1,764 relabelling checks |
| Colour sector at contact and beyond | Stationary cell owners 48006007 (stocks A, B) and the mobile ports of the chamber | Material occupations and exchange parities | Material meter $H$ in the singlet and octet sectors | Spectral comparison on a commissioned chamber | Separated against contact blocks; route register with bare and sharp electric records |

The separation used is a journal arrival count: the number of record transfers from the donor through the enrolled network. It is no ruler. No observer in these records holds a calibrated length or an energy reading.

## Native records, commissioned apparatus, supplied inputs and declared constructions

| Kind | Pieces |
| --- | --- |
| Native records of the archive | The opening booking of donor 48006004 into home 48006002 and its inverse; the primary electric readings of every enrolled seam; the 28 archived one-contact transfers between a colour and a neutral retained single; the enrollment and refusal of every gateway on the camera |
| Commissioned apparatus | Every booking after the opening (the 197-booking program and the twenty finite pulse programs); every forward face update on copies; the parked copy; the colour-sector chamber with its second stationary colour, lower weak compensation and selected colour sector; the equal-amplitude route register |
| Supplied inputs and calibrations | The charge calibration $(0,1,1,1,0,-3,-3)$ in thirds of the electric unit for vacuum, three colour levels, two weak levels and the double ([specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)); the stock dictionary that names the three colour levels; the stock labels replayed from the archived offsets, seed and shot |
| Declared constructions | The face chart of enrolled hexagons and the step $h=1/3$, which the specification lists under the declared preparation; the field budget $U$ as the work reader; the material meter $H$ compressed to the declared chamber domain; the charge-only comparison $R(s,t)$ |

## Falsifying outcomes

| Claim | Outcome that would count against it |
| --- | --- |
| The opening costs 1/2 on the parked copy | Any parked-copy budget other than 1/2 at any of the four radii |
| A commissioned program lowers the budget at fixed endpoints | A driven budget at or above 1/2, a changed terminal charge, or a spectator not returned |
| The twenty infima lie below 1/2 and are approached, not attained | A stationary minimum that differs from the stored infimum; a finite budget below the infimum; a finite budget whose double leaves $\mathbb Z[1/3]$ |
| Equal journal separations give unequal charge-only costs | Overlapping Rayleigh intervals at the two eight-hop receivers |
| The tested electric work is colour-blind | Any colour word with a different field, work or budget on any path (a counterexample to `run_class`) |
| The material meter separates colour only at contact | A nonzero separated-block difference, or a sector difference outside $[0,3/2]$ |

## What was known before the runs

All results are retrospective. The row 22 receipts were committed on 4 December 2026 (commits `5bba24dd8`, `2ee63b133`, `357e06b93`) and the colour-relabelling receipt on 6 December 2026 (commit `99a09691a`). The OpenWave criterion and its Cornell target were public before any of them. The opening booking is the first case of the row 12 cohort file `row_12/neutral-reference-cuts.json`, committed on 3 December 2026 (commit `ce09156cd`), which the row 22 record names as taken before the separation trials. The 197-booking program comes from the rounding compiler of the controllability proof ([`field_control.py`](../../model/candidate_laws/reciprocal_seam/openwave/row_22/field_control.py), `controller`, depth 1) on the radius-4 chart. Its aim is to cancel the changing part of the field, which lowers the budget. It was then replayed unchanged at radii 8, 12 and 24. The twenty pulse programs were selected on the archived preparation as the first face whose pulse lowers the budget. The choice ledger is in [PREMISES.md](PREMISES.md).
