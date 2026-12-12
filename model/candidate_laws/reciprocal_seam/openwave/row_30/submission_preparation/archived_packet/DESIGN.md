# Design and interpretation (gate G0)

**Scope:** OpenWave row 30, read on a supplied periodic array of Reciprocal Seam twelve-port cells under a specified continuous exposure. Local grade Partial ([scorecard entry OW-30](../../model/evaluation/openwave_criteria.json)). Filing verdict HOLD. Every result below was known before this document was written. This is a description of known results and of a future reproduction. It is no preregistration.

## The clauses of the published simplest test

The official requirement reads: "Recover the Klein–Gordon energy–momentum relation for propagating matter using independently identifiable spatial and temporal observables." The simplest test is "emergent ω² = k² + m² for matter waves", regime dynamic ([simplest test at the recorded revision](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L136), [acceptance review line](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/README.md)). The package reads five clauses from these words:

| Clause | What it asks of observers' records |
| --- | --- |
| C1. The relation ω² = c²k² + ω₀² | A frequency read on a clock and a wavenumber read on a ruler, at several settings, fit one c and one ω₀ with a held-out setting |
| C2. Emergent | The relation and its gap come out of the candidate's own process; nothing that fixes them is supplied |
| C3. Propagating matter | The excitation whose frequency is read travels, and the same excitation carries the relation |
| C4. Independently identifiable spatial observable | A spatial reading (wavenumber, and which direction is space) that does not borrow the clock |
| C5. Independently identifiable temporal observable | A clock that does not borrow the spatial reading, with a stated unit |

## Observers, records, observables

All results stand on fresh copies of supplied preparations. No result uses a journal version, a dependency rank or a scheduler step as elapsed time. The labels below say which of four kinds each piece is: native record (from the released archive), supplied preparation, commissioned apparatus, declared construction.

| Observer | Its records | Observable computed from the records | Kind |
| --- | --- | --- | --- |
| O, the receiver of a two-arm path interferometer on the 384 by 384 periodic array | X and Y bright outcomes on two path quadratures, 2^25 copies per bank, at 14 waits of 1 to 8,192 dimer ticks, for each branch of four held settings | The signed frequency of the target arm relative to a stationary neutral parked at the valley line E* (the corner doublet at K = (256, 128)) | commissioned apparatus on a supplied preparation |
| The dimer clock: an isolated neutral dimer with even and odd energies 8 and 9 | Right-end transfers at 1/4, 1/2, 1 and 3 ticks; alternation stamps through tick 8,192 | The exposure T per tick, read by binomial inversion of the quarter-tick rate sin²(T/8) | commissioned apparatus with a supplied read calendar and a supplied controller range 0 ≤ T ≤ 4π |
| Translation readers T0 and T1 | X and Y bright outcomes comparing translated and held preparations | The two primitive translation indices of each held source, hence the longitudinal offset k = h − j/2 and the transverse winding η = j | commissioned permutation of cells by full stock swaps |
| The current reader at K | Directed-mouth current outcomes +1/2, −1/2, 0 | The cone coefficient interval s ∈ [0.002780320, 0.002836968] | commissioned apparatus |
| Column detectors on the transverse strip | Occupied column of every copy after 1,024 dimer ticks | Mean displacement of a localized packet | commissioned apparatus on a supplied preparation |
| Owner 3 of the complete Level 1 sphere | Load arrival of a launched neutral stock at exchange exposure two | Arrival fraction against a frequency-domain forecast | native record (wiring, enrollment) with a supplied stock and exposure |
| A two-arm analyser on a six-site Level 202 face | Real and imaginary translation contrasts for spatial settings m = 0, 1, 2 after 0, 1 and 4 waits of ordinary repair and a face step | Relative temporal phase advance of each spatial setting | native formation and native ordinary repairs, commissioned translation and ideal analyser |

Interpretation. The signed frequency of O's target arm relative to its parked reference is read as the energy of the travelling stock above the valley line, in units of the exposure. The translation indices are read as the wavenumber along the longitudinal and transverse directions of the array. The packet's terminal column is read as travel. These readings are step-of-derivation interpretations of computed outcome laws. The counts in the receipts are seeded draws from those laws ([caution 7.40](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#740-do-not-present-draws-from-a-computed-law-as-measurements)); the computed values carry the claim.

## The theory's prediction

[CELL_SPECTRUM.md, line 38](../../model/candidate_laws/reciprocal_seam/openwave/row_30/CELL_SPECTRUM.md#a-bound-for-the-massive-longitudinal-reading): "The limiting signed frequencies obey $\omega^2=s^2 k^2+3s^2\eta^2/4$." Line 34 to 36 of the same file give the uniform finite bound on the declared mode family. The same line states that the term $3s^2\eta^2/4$, the gap of the Klein-Gordon limit, is set by the independently selected transverse mode, and that the full two-dimensional cone has zero gap.

## Candidate and domain

Reciprocal Seam ([specification](../../model/candidate_laws/reciprocal_seam/SPEC.md)). The array repeats the internal graph of Level 202 owner 1431127786 (release `20261203-electric-seams-v1`, radius-7,904 manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`) and its three enrolled mouths 0, 2 and 8 on the regular two-owner tangent. All 30 internal bonds and the three mouths of each cell are open throughout flight. The material generator is the contrast and odd-exchange sum on every active bond, with coefficient eight on the squared load difference and unit coefficient on (I − S)/2, held as one time-independent exposure. The record calls the repeated topology and the common time-independent exposure apparatus settings; the scorecard calls the periodic wiring and the continuous exposure specified preparations. Domain: one neutral load-one upper weak stock on vacant ports, period N = 384 (refinement N = 48 to 1,536 for the spectral bound), the lowest conical doublet.

## Supplied inputs

1. The periodic wiring: the repeated motif of owner 1431127786 with mouths (0, 2, 8) on the two-owner tangent.
2. The continuous exposure of all internal and gateway bond generators, held fixed during free flight.
3. The coefficients 8 and 1 of the contrast and exchange terms, inherited from the joined-seam prototype of 1 December 2026.
4. The neutral stock on vacant ports, split across the 24 ports by a spanning tree of the physical bonds.
5. The phase plates that select the winding: j = 0, 2 and −2 at the held settings (1, 0), (1, 2), (4, 2), (1, −2).
6. The coarse energy window [40, 41) with enough resolution to separate the two signs.
7. The translation reader, a commissioned permutation of cells.
8. The dimer clock, its read calendar of π exposure per tick, and the controller range 0 ≤ T ≤ 4π that excludes the alias 7π.
9. The packet envelope: Gaussian around longitudinal index 266, standard deviation two momentum bins, transverse index 128 (η = 0), 1,024 ticks.
10. The statistical budget: 2^25 copies per bank, a 2^32 cumulative grid, 270 registered marginals within a Bonferroni allocation for 320, simultaneous coverage at least 99%.

The [choice ledger](PREMISES.md) gives each piece its source, date and verdict.

## Falsifying outcomes

| Claim | Outcome that would count against it | Detector |
| --- | --- | --- |
| The held frequency is the forecast cone frequency | A signed clock interval disjoint from the finite forecast built from the current calibration, the measured indices and the bound C = 51/21807104 | O's quadratures; gate "Held clock and spatial forecast disagree" in [cell_readings.py](../../model/candidate_laws/reciprocal_seam/openwave/row_30/cell_readings.py) |
| The clock resolves the sign | A signed interval that contains zero, or an ambiguous winding at any wait | O's quadratures across 14 waits |
| The spatial reading is unique | Two or no compatible translation indices within twice the Hoeffding radius | Translation readers |
| A localized stock travels | Released means within 0.156 column of the quiet control | Column detectors |
| The limit holds with a uniform bound | A refinement mode outside $a(B/352+C(r+aB)^2)$ | Exact spectral map |
| The relation has one form at every winding | A held-out relative miss far above the fit's leading-order error (no numeric threshold was written before the winding test) | Exact spectral map |

## What was known before the runs

All results are retrospective. The row 30 criterion is in this repository's scorecard since 21 November 2026 (`bfac2cd01`), with row 30 work on Interval Echo from the same day (`44f7680df`), before the Reciprocal Seam law was registered on 1 December 2026 (`4f0dc0847`). The periodic array, the continuous exposure, the held settings and the packet entered with the row 30 work in commit `0abd2aae7` on 4 December 2026; the held clocks against measured wavelengths entered in `bbaba18d9` the same day. The winding test of the choice ledger ran on 6 December 2026 (`99a09691a`) with the array results known. The settled-matter face experiment entered on 3 December 2026 (`2125dadc6`). No G1 registration and no upstream task precede any of them.
