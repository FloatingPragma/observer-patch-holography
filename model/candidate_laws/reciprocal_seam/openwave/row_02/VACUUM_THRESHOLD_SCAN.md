# Does a charge-neutral vacuum threshold fix the weak rest energy?

The registered material operations in the tested interface cannot start from a vacant material region and populate the charged-tag sector with a material-neutral work bank. The obstruction is stronger than electric-charge conservation. They independently conserve the colour and weak constituent counts. Two added gauge-singlet vacuum spectrometers on the named Level 13 receiver resolve an actual neutral gap in their calibration models, but both leave one exact ambiguity in the weak energy. [Joint weight and receiving-sector records](vacuum-threshold-scan.json)

## Native conservation test

Enumerate all 49 input columns of the seven-level charged write and all 102 nonzero output branches. In the slot order vacancy, three colours, weak upper, weak lower and weak determinant double, the separately carried counts are

\[
N_C=(0,1,1,1,0,0,0),\quad N_W=(0,0,0,0,1,1,2).
\]

Each branch preserves both sums. Full swaps, the adjoint write and the block-diagonal port turns also preserve both. Thus the physical stock sector on a vacant initial preparation is invariant under the tested operations with a work reference that carries none of these stocks. This predicts zero probability of a material-vacuum-to-determinant transition at any work gap, whether or not the clock is given SI units. It is consistent with the earlier donor comparison, where an upper single was moved from an already loaded source rather than created above vacancy. [Previous donor experiment and additive rank](defect_comparison/electron_decision/rest_readout/README.md)

## Gauge-respecting sensitivity controls

The experiments use two actual material circuits on Level 13 receiver 1,014,049, with all other contacts parked and fresh prepared states. The pentagon 0–1–9–4–11 holds one of each of the five code stocks in its fully antisymmetric determinant. The four-port loop 5–0–1–9 contains the three colour states and the weak determinant double in its fully antisymmetric ordered-slot state. The double transforms as the determinant of the weak block. Both states therefore transform by the determinant of the combined trace-balanced turn. The simulation checks this with each of the twelve registered common-chart current generators, and checks 120 and 24 ordered material columns respectively. Each state has (N_C=3,N_W=2) and total electric charge zero. The unshifted seam energies are 5 and 20 on their respective circuits. These energies follow from each bond's measured antisymmetric exchange contribution and the two contrast bonds at the double in the four-port control. Neither gauge result asserts independent local gauge invariance without the carried common chart.

Supply an explicit work-to-singlet transition between the blank ring with an excited work weight and the target singlet with its weight down. This comparison preserves the common gauge symmetry but changes total stock numbers. It is an extension used solely as a positive control. Its coupling is fixed across the scan. It is not present in the registered native service. The simulated pulse can do switching work away from resonance. The measurement is a line scan, not a claim that a detuned detector deposits exactly the pair's energy. The meter reads both ring and weight outcomes.

Fit the unknown detuning centre from the first seventeen settings. Predict sixteen fresh settings with a different pulse duration and a half-step offset of the weights. Each setting uses 262,144 copies. An independent matrix exponential and the closed two-level solution agree. Every one of the 96 held detector comparisons agrees within the simultaneous probability radius 0.004691. The interval inversion also covers every line in the declared range consistent with the simultaneous training count bands. Turning off the added transition gives zero target clicks at all 102 checked weight settings. The exact native null comes from the conservation statement above, not from those finite dark counts.

| Hidden calibration offsets per weak and colour constituent | Pentagonal line fit | Four-port line fit |
|---|---:|---:|
| (1,2) | 13.00041 | 27.99994 |
| (2,2) | 14.99988 | 29.99999 |
| (2,4/3) | 12.99986 | 28.00019 |

The meter resolves an unmatched one-unit shift per weak constituent. It cannot see the last row's compensating change. The first and third physical calibration models have exactly the same detector law on both tested subspaces, despite distinct assignments to each weak stock.

## Which remaining comparison would locate the weak energy?

Before electroweak breaking, the common hypercharge direction is (6Y=2N_C-3N_W). Hence every common-gauge-singlet threshold out of an empty reference has ((N_C,N_W)=(3k,2k)). Its shift in an additive work ledger is always (k(2\lambda_W+3\lambda_C)). Changing geometry or collecting more neutral thresholds cannot lift the direction ((\delta\lambda_W,\delta\lambda_C)=(1,-2/3)) on this interface. This ambiguity concerns the declared additive energy comparisons. It does not rule out a covariant dispersion test, a threshold on a physically different reference, or measuring another excitation by phase. Electric neutrality of one upper stock alone would give a different probe only on a physically identified reference that absorbs or compensates its other gauge charges. Its weak hypercharge is (-1/2), so a vacuum–upper comparison is not a singlet transition in the unbroken test.

The entropy comparison and neutral threshold can now distinguish a support gap and a sum of sector gaps. They do not determine the original charged excitation's rest phase. The next independent target is a reference that fixes one of the separate sector energies on the same detector interface, or a new freely propagating preparation with a reproducible common energy–momentum shell. The latter must be distinguished from the bare guide, which already fails the held-out relativistic recoil comparison. No physical rest mass in kilograms follows from this scan. [Finite-reservoir entropy follow-up](FINITE_RESERVOIR_MASS.md) · [Recoil fit and held diagnostics](../../spacetime/DISTANCE_RECOIL.md)

From the RER checkout:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.vacuum_threshold_scan --verify
```
