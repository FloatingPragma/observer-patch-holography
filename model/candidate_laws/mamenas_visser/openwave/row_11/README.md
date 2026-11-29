# Exactly three charged-band minima on the monitored return

**The three minima and their mass hierarchy are demonstrated on the each-turn charged-return guide. OW-11 is Partial on Mamenas–Visser.** The daughter counts independently order three preparations as light, middle and upper. Two laboratories' recoil measurements on the reoriented fine chart give **1 : 206.7585 : 3477.3370** and **1 : 206.7265 : 3476.7989**. A frequency-only detector on the same input can identify about 77.5% of the launch tags when each return is observed and about 64.8% when the comparison is deferred. The latter difference distinguishes the contribution of the measurement to the three physical readouts. [Design](DESIGN.md) · [New counts, held predictions and source digest](results.json) · [Three-tag daughter and recoil records](../../../../experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/README.md)

## Which premise gives exactly three minima?

Let \(g_j\) be a standing phase read on charged role \(j\) per accepted material service. On the measured translating guide the two-service word has trace \(2\cos(2g_j)\cos(2q)\). The finite OPH phase-shell theorem implies

\[
\sin^2 E_j(q) = \sin^2 g_j + \cos(2g_j)\sin^2 q.
\]

The observers need only establish that the three resting gaps are distinct and positive, and that each coefficient \(\cos(2g_j)\) is positive. Both conditions hold on all six source/mesh combinations in each laboratory. The smallest lower bound on any coefficient is **0.99910097**. On the released even sublattice each reduced Brillouin zone contains exactly one zero of \(\sin q\). On the positive principal branch, \(\sin^2 E\) is increasing. These premises therefore establish **one and only one minimum per charged role**, at \(q=0\), including momenta where two finite-count measurements would be unable to resolve the energy difference. Three independent addresses exhaust the specified accepted return. Its refusal output is counted separately. [OPH finite phase-shell theorem](../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) · [Minimum and arbitrary energy-reader bounds](BandMinima.lean)

The moving receiver used 180 independent held trace banks across the three source charts, two meshes, three roles, five momenta and two laboratories. All agreed with the forecasts made solely from each original standing-frequency interval. The full two-rail matrix also obeyed the trace identity on all 27,648 enrolled role/momentum/lab combinations. The source tomography at mesh 64, recoil masses and detector-selected role order belong to the original experiment. The new detector counts use its unchanged source and actual bookings. The original physical-unit readout used a replayed appointment clock and one external muon mass. The ratios in this study cancel that mass unit. The charged attachment and conditional spatial shifts are supplied. [Standing and moving instruments](__main__.py) · [Full-matrix cross-check](test_minima.py)

| Reoriented fine chart | Middle/light from first recoil | Upper/light from first recoil |
| --- | ---: | ---: |
| Lab A | 206.7585 [206.5180, 206.9995] | 3477.3370 [3473.2884, 3481.3951] |
| Lab B | 206.7265 [206.4861, 206.9674] | 3476.7989 [3472.7514, 3480.8555] |

Bands are outward-rounded from the original simultaneous recoil intervals. The benchmark's 207 and 3477 are rounded ratios. The measured central electron/muon ratio inverted is about 206.768. The new measurements have joint 99% counting coverage across their detector banks. Combining the separately bounded original and new measurements gives at least 98% coverage, conditional on each declared chart and source. The earlier fixed level-13 chart gives middle/light around 209.48. The sharper signed-displacement measurement compares the original and reoriented muon calibrations independently. [Original physical comparison and independent recoil settings](../row_24/README.md#ow-11) · [Charge, velocity and rebooking controls](../observer_metrology/electron_inertia/rebooking/README.md)

## Can one frequency reading identify the same three charges before monitoring?

Retain every launch at the finest mesh. A controlled-duration Fourier meter samples 131,072 possible service counts and reports one of three frequency regions, or a refusal. Its decoder knows the independently measured standing frequencies and never sees the source address. With no intermediate equality record, the complete positive-circular transfer is \(I-P+uP\), with \(P\) the measured rank-one selector. At every duration the two complementary components have only two phases. Thus any energy-only reader sees a common pair of distributions, with weights \(1-p_j,p_j\). With equal initial tag probabilities its best possible average correct decision is at most \((1+\max p_j-\min p_j)/3\). This bound holds for arbitrary resolution, even if the reader perfectly discriminates the two poles. The prior selector census bounds that ceiling by **0.647787** across the fine charts. The new unmonitored readings agree. [Projector-power theorem](../../../../experiments/mamenas_visser_family_measurements/family_discriminators/charged_leptons/AddressSpectrum.lean) · [General detector inequality](BandMinima.lean)

Checking equality at each service physically changes the successful amplitude to \(z_j=1+p_j(u-1)\). All three refusals remain in the denominator. Even so, the frequency-only reader achieves a simultaneous lower bound above **0.77384** on every tested chart. This exceeds the exact unmonitored ceiling. It establishes that the complete three-minimum result above belongs to the monitored instrument. To attach these minima to three intrinsic charged-lepton excitations requires the same measured charge and rest energies on material whose native production and propagation distinguish those three roles. The four separately weighed sphere returns span only a factor of 2.410. [Frequency counts and refusals](results.json) · [Same-source address interventions](../../../../experiments/mamenas_visser_family_measurements/family_discriminators/charged_leptons/README.md) · [Independent sphere source audit](../row_24/README.md#ow-11)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_11
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/BandMinima.lean)
~~~
