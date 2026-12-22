# The actual upper donor matches the original axial-blank guide

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD.**

Preparing the native upper ray f against the axial host e repairs the source/reference mismatch. The same (0,1) retained emitter releases an actual f specimen with probability **1/2**, leaving its donor in e. That specimen enters the existing native_record guide family with its original axial blank and conjugate circular code, at the fixed sqrt(2) standing setting matching the actual source. The historical guide setting 2/N is not substituted for this source context. At zero winding its observed phase is positive, about **0.88044 radians per period**. The independently measured common phase includes zero. No absolute value is substituted for a negative branch, and no changed blank is needed. [Complete source and guide records](results.json) · [Exact preparations and ancestry](DESIGN.md)

The two simulated laboratories resolve the actual source branches as follows. Each row includes all three guide sizes, with the intervals rounded outwards.

| Actual donor / collector host | Centered zero-winding frequency, both labs |
| --- | --- |
| e / lowest g, earlier guide code | −0.44053 to −0.43990 |
| f / lowest g, earlier guide code | +0.43989 to +0.44052 |
| f / axial e, original guide code | +0.87958 to +0.88120 |

The first two cohorts verify that the lower e source occupies a negative centered branch. The third is a physically different, explicitly recorded preparation of the **same native emitter**, using the f donor and e collector. Its incoming specimen and returned receiver are calculated with every complete six-level source Kraus branch. The source-sign/level table contains four outcomes of probability 1/4, with all 32 sign/level bins retained. A second native comparison splits that actual received specimen; both signs and their parity correction are retained. No operation recreates the source at the guide entrance.

The native original guide's axial ray is e, with circular pair g,f. Its turn has opposite clock phases on that pair and fixes e. Therefore its code determinant relative to the blank is one. The two-register reference ee versus (gf−fg)/sqrt(2) tests that assertion directly. Across both labs its common-phase intervals are contained in [−0.000492,+0.000568]. The detector frame uses the calibrated complex rail coefficients with the conjugate return projection. A second temporal stop independently checks the same phase character.

## The same-source generator and charge attachment

Every source branch commutes with the sum of the identical endpoint clock generators; the largest numerical commutator entry is below 2.5×10⁻¹⁶. In a successful f/e event the donor loses one native clock gap and the collector gains that same gap. Adding any common occupied-sector scalar to both levels cancels from the f−e excess. This internal excitation does not inherit the bulk occupied-material energy ambiguity of a different source. [Source-relative and conditional mass identities](SourceBranch.lean)

The conditional receiver also has the same isotropic conserved-marker and native Ramsey-clock response as its e host. Both occupy the same sector. The exact source/body calculation gives zero excess in the already calibrated finite Coulomb-source dictionary, for every meter q0P0+q1P1. It does not require an independently guessed charge unit or a polarization sign. Identifying the physical current family retains the stated scope of that dictionary. [Source-specific Coulomb assay](../coulomb_source/README.md)

The guide retains comparison payloads and uses tag-heralded retries; its ordinary product turns are on separate delivered witnesses. The standing coin is the actual native local turn. All no-emission, accepted orthogonal, divider-refusal and timeout outcomes remain in the original-start denominators. The program uses the existing exact wire-tape marginal and does not claim a fresh archive of every internal tape.

## Exact remaining mass interface

The positive signed source phase and its conserved, host-relative generator excess are established. The finite mass bound needs that **same excitation's** observed time/spatial character attached to the observer's physical clock and future-causal translation representation. It then gives m≤E; a phase upper bound and positive lower bound on that clock interval give E≤phaseUpper/durationLower in the chosen units. No direct calorimeter or tiny-mass readout is additionally required when this theorem attachment holds.

One sufficient bridge identifies the conserved source f−e generator excess with this emitted packet's positive physical energy under the actual source/receiver proper-time group and its OPH future-causal representation. If that bridge is established at emission and carried by the native intertwiner, no separate direct clock acquisition during flight is required. Alternatively, a mass bound inferred from the guide phase needs the padded epoch counter joined to an actual observer clock or an applicable finite time-translation receipt. A light-reference comparison uses the same unit. These are source interfaces, not evidence that the repair law is false. The guide's recorded target-aware design ancestry is a separate submission assessment.

Run from RER:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.positive_branch --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09/positive_branch
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/positive_branch/SourceBranch.lean)
```

These are finite instrument probabilities and seeded simulated draws. No physical laboratory acquisition, mass in eV or full OW-09 filing clearance is asserted.
