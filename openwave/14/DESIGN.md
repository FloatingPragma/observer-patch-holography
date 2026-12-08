# Design and interpretation (gate G0)

**Scope**: the charge-profile clause of OpenWave row 14 read on the Reciprocal Seam law, on the neutral three-tag colour singlet that the row 13 records specify, in port ranges of the twelve-port cell. Local grade Partial. Filing verdict HOLD. Every result in this package was computed and published before the package was assembled. This document describes known results. It is no preregistration.

## The row

| Item | Text and source |
| --- | --- |
| Criterion | "Baryons: mass ordering + charge profile" ([OpenWave `MODELS.md` at `a592cc61`, line 116](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md#L116)) |
| Published simplest test | "m_n > m_p; positive core, negative shell" (same line; regime static) |
| Requirement as the scorecard records it | "Distinguish neutron and proton, obtain a heavier neutron and resolve the positive-core and negative-shell charge distribution." ([OW-14 in openwave_criteria.json](../../model/evaluation/openwave_criteria.json), source [`753232ca` line 116](https://github.com/openwave-labs/openwave/blob/753232cac4976ab2ca208eb99d73fe7ac88ef333/MODELS.md#L116)) |
| M10 mark at `a592cc61` | 🚧 on the pinned candidate Interval Echo ([line 449](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md#L449)) |

## Clauses of the simplest test

| Clause | Named observers and their records | Observable from those records | Interpretation | Control |
| --- | --- | --- | --- | --- |
| "m_n > m_p" | Not yet read. The records that would carry it: a weighing observer reads two identified candidates on one energy reference and its own clock, or the receivers of the three products of a decay of the neutral candidate into the charged one read the release on that reference ([solution sheet, lines 18 to 20 and 59 to 69](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_14.md)) | Inverse curvature of the lowest zero-momentum line of each identified singlet sector, or the equal-inventory release | Rest-energy ordering of the two identified candidates | Designed and not run: equal curvature on the weak-doublet pair; a planted offset that shifts the absolute difference by its value and leaves both ratios unchanged |
| "positive core, negative shell" | Registered home 48006002 (source station) and receiving owner 48006004. Each holds the sharp charge record of its twelve ports, read as the outward sum on each closed cut of a balanced opening, and the arrival counts of its range survey | Signed charge on each range shell about a centre fixed by the composite's own records; the expected inner charge of a nested aperture that reaches range r with weight x^r; the signed second moment | Positive inner and negative outer charge of the neutral candidate, in port ranges | 28 placements of the two lower weak stocks on the same eight occupied ports; two centre rules; the two stations |

## Candidate and domain

- Law: Reciprocal Seam ([specification](../../model/candidate_laws/reciprocal_seam/SPEC.md)), with the declared charge dictionary of its electric comparison ([electric.py](../../model/candidate_laws/reciprocal_seam/electric.py), `CHARGE_THIRDS`) and the booked full exchange that writes the signed charge current (`swap_term`).
- Chamber: three complete twelve-port cells of owners 48006007, 48006002 and 48006004, with their 90 internal seams and two enrolled gateways, 92 seams in all. The geometry and the incoming booking come from the [row 12 separation instrument](../../model/candidate_laws/reciprocal_seam/openwave/row_12/colour_string_tests/separation-work.json) on release `20261203-electric-seams-v1`, radius-7904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
- Domain: one supplied preparation at one home, its delivery along one registered schedule, static sharp readings at the two stations. Port ranges 0 to 3 on one cell.

## Supplied inputs

Each input is named by kind: supplied preparation, commissioned operation, declared construction or native record.

| Input | Kind | Source |
| --- | --- | --- |
| The neutral three-tag colour singlet: ordered colour pairs on local ports (0,1), (5,9), (7,10) in a determinant colour singlet of 48 signed words; lower weak stocks on ports 11 and 4 | Supplied preparation, prepared on fresh replicas of home 48006002; loading the chamber is a commissioned operation | [Row 13 tagged composites](../../model/candidate_laws/reciprocal_seam/openwave/row_13/TAGGED_COMPOSITES.md), [receipt](data/tagged-composites.json) |
| Charge dictionary: a colour stock carries +e/3, a lower weak stock −e; an antisymmetric colour pair reads +2e/3, a pair with a lower weak stock −e/3 | Declared calibration of the law | [electric.py](../../model/candidate_laws/reciprocal_seam/electric.py), [row 13 README](../../model/candidate_laws/reciprocal_seam/openwave/row_13/README.md) |
| The 58 booked full exchanges (11 tag setup, 36 delivery, 11 tag sort) that carry the tags to owner 48006004 and restore their prescribed sites there | Registered schedule of the row 13 transfer; each booking is a native exchange with its current write | [Row 13 transfer](../../model/candidate_laws/reciprocal_seam/openwave/row_13/TRANSFER.md), [receipt](data/transfer-barrier.json) |
| Balanced opening: a spanning-tree field that makes each one-port cut read its tag charge before the first booking | Declared construction; another tree adds a divergence-free field that cancels on every closed cut | [check.py](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/check.py), lines 34 to 44 |
| Port range: the shortest arrival count of a neutral upper stock on the twelve-port cell, one booking per crossed seam | Declared routing unit on the registered carrier | [tagged profiles README](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/README.md) |
| Load centre: the port that minimizes the sum of squared ranges to the occupied ports; tied minima weighted equally | Declared reader; the tie rule is part of the observer protocol | same |
| Contact-energy centre: each home port weighted by half of the mean contact energy of every touching seam, gateway included, on the contrast and exchange meter | Declared reader on a commissioned meter | same |
| Aperture: a nested aperture reaches range r with probability x^r, 0 < x < 1 | Declared reader family | same |

## Falsifying outcomes

The outcomes below are representable on the stated domain. Each is a reading of the records named above.

1. The inner aperture reads zero or negative charge at some x in (0,1) about either centre. The proof [`both_apertures_positive`](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean) excludes this on the measured shells. The 28-placement control shows that the same reader returns a negative inner charge on 14 placements of the same occupied ports.
2. The signed second moment is zero or positive at either station on either rule.
3. The receiver's one-port cut readings after the 58 bookings differ from the source tag charges, or the booked currents differ from the native current write.
4. The two centre rules give opposite signs of the inner aperture or of the second moment.

The design sheet written before the measurement names as falsifier "shell signs that reverse between the two centres" ([solution sheet, lines 67 and 68](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_14.md)). Read shell by shell, the first shell reads −1/3 e about the load centres and +2/3 e about the contact centre. Read as the sign of the inner aperture and of the second moment, the two centres agree. The research record uses the second reading. [CONTROLS.md](CONTROLS.md) keeps both.

## What the law contributes

At the source station the profile is a static reading of the supplied preparation: the shell charges follow from the tag charges of the declared dictionary, the ranges of the cell and the centre rule. No step of the law enters the load-rule profile at that station. The law enters in two places. The contact-energy centre comes from the contrast and exchange meter on the 48 colour words. The receiver's profile comes from 58 native exchanges, whose current writes carry the charge record from home to receiver and restore the prescribed sites. [CONTROLS.md](CONTROLS.md) lists the identities and the controls not run.

## What was known before the runs

| Date (record) | Event |
| --- | --- |
| 4 December 2026, commit `d7356125b` | The neutral three-tag preparation, its ports and the 58-booking transfer are fixed for the row 13 binding test. The published row 14 test was public. The records give no reason for the specific ports. |
| 6 December 2026, commit `99a09691a` | The row 14 solution sheet names two centres "fixed beforehand (load centroid from occupation reads, energy centroid from meter reads)" and the falsifier quoted above. No tie rule and no aperture family are named. |
| 6 December 2026, commit `4d3108988` | The profile, the tie rule, the aperture family, the 28-placement control and the proof are published together. |
| 8 December 2026 | This package is assembled from those records. |

All results are retrospective. No prospective registration precedes them.
