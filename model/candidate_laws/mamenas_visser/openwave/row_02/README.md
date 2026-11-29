# Electron rest energy on a returned Mamenas-Visser defect

Two observers can find a sector defect, follow an oscillation inside it and compare the oscillation with a second copy at the opposite side of the cell. On the hypothesis that the smaller internal gap represents **511 keV**, the separated copies give **1,022 keV**. Reading the corresponding transition on the opposite material sign gives **1,337.815 keV**. This rules out that assignment of the two sectors to the electron and positron at a common booking and clock rate. [Observer records](results.json) · [Method and finite implications](METHOD.md)

| Four accepted ticks, in units fixed by the one 511 keV anchor | Computed | Observer bank A | Observer bank B |
| --- | ---: | ---: | ---: |
| Two identical defects at antipodal ports | 1,022.00 | 1,024.39 [1,002.71, 1,046.35] | 1,022.54 [1,000.73, 1,044.62] |
| Second defect given a different measured contrast | 1,174.93 | 1,175.49 [1,152.67, 1,198.59] | 1,174.04 [1,151.34, 1,197.01] |
| One defect, both source and host sectors interchanged | 1,337.82 | 1,337.83 [1,326.40, 1,349.41] | 1,336.50 [1,325.09, 1,348.05] |
| Interchanged sectors, control with equal local gaps | 511.00 | 510.91 [508.48, 513.35] | 510.88 [508.45, 513.31] |

The last two columns are seeded simulated detector draws with simultaneous 99% counting intervals rounded outwards. The computed column follows from the measured booking held fixed during service. The time unit is the traveller's accepted repair tick. The conversion assigns an energy scale to an internal transition. [Design, sources and controls](DESIGN.md) · [Reproduction code](__main__.py)

## What the observers locate

A source spreads one minority sector over all twelve possible ports. The first native sector read returns one address, each with probability $1/12$. A second reader recovers that address with certainty. A uniform host gives zero minority addresses. The number of marks comes from preparation, and the first sector read localizes the mark. Preparing a phase probe inside that returned sector gives a readable internal motion. An axial launch on the same port produces no fringe motion. [Complete words and source-off control](results.json)

In the two-source experiment each source initially covers six ports. Six of the 36 possible returns are antipodal and 30 are closer. At the two antipodal ports the local readers compare the four joint choices of phase analyzer. In this arm the native channels act on disjoint ports, so the phase of identical internal transitions adds exactly. Changing the second stock moves the joint reading. This tests the receiver's ability to resolve that shift. The energy cost of forming a defect relative to the host needs a separate measurement. [Separated-source readout](spectroscopy.py)

## Which electron assignment fails

Across every ordered seam and every common positive contrast the ratio of the two fundamental internal gaps is $(3+\sqrt5)/2$. Even allowing the outer transition in either triplet, the closest ratio of a sector-0 transition to a sector-1 transition is **1.309017**, outside the one-percent equality band. Reversing circular polarization *within* a triplet preserves the absolute frequency and the material sign. An independent electric-charge reader would decide whether either polarization has the opposite electric charge. [Finite gap calculation](METHOD.md) · [Positronium spectroscopy](https://doi.org/10.1103/PhysRevA.48.192) · [PDG electron–positron comparison, page 2](https://pdg.lbl.gov/2026/listings/rpp2026-list-electron.pdf)

In a direct comparison between the occupied and bulk sectors the registered service gives zero fringe visibility. A weaker sector measurement gives **0.866025** in the same apparatus. An arbitrary scalar phase per recorded sector leaves every native branch probability invariant. The defect's rest energy relative to the bulk cannot be read from that phase. A recoil or formation-work measurement on the returned excitation could supply an independent energy reference. [Finite record theorem](BranchPhase.lean) · [Conditional and unconditional detector probabilities](results.json)

**Local assessment.** Partial for the localized return and measured internal transitions. The electron rest-energy identification is open. Interval Echo has a held vacancy with a host-referenced formation line of 35 exchange units, an independent separated-copy reading and a failed bare-conjugate comparison. The Mamenas-Visser anchor here calibrates a different observable. The official M10 cell is untested on its Interval Echo pin. [Interval Echo experiment](../../../interval_echo/openwave/row_04_compact/README.md#a-511-kev-anchor-on-the-unit-filled-host) · [Official M10 cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#oph-m10)

## Replay

Run from the research repository root.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.mamenas_visser.openwave.row_02 --check
OPENBLAS_NUM_THREADS=1 python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/row_02
```

To verify the history theorem, run these commands from the RER `Lean` directory.

```sh
lake build EventAlgebra.NativePublicEventGrammar
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean
```
