# Neutral flavour records on a three-seam flight

Two simulated observers see local three-tag mixing at the source of up to **16.21%** after one registered Mamenas–Visser booking. One, two and three seams away, each native receiver reads the same three probabilities of \(1/3\) for every source tag. The largest measured departure from \(1/3\) is 0.156 percentage points, rounded upwards. The simultaneous 99% bound is 0.404 percentage points. The local records support three internal tags. The native flight supplies no measured oscillation frequency or mass splitting. [Counts and public bookings](results.json)

| Registered target | Closest reading | What would distinguish it |
| --- | --- | --- |
| Electron neutrino and electron antineutrino channel | Any of the three mixing tags or its conjugate analyzer setting | An electron or positron identifying the ordered charged-current production and detection events |
| Muon neutrino and muon antineutrino channel | The same three tags | A muon or antimuon identifying those vertices on the travelling preparation |
| Tau neutrino and tau antineutrino channel | The same three tags | A tau or antitau identifying those vertices on the travelling preparation |

The coordinate labels A, B and C and their conjugate analyzer settings are supplied laboratory frames. Every permutation of their proposed lepton names fits these measurements. A conjugate setting does not decide whether the physical neutrino is a Dirac or Majorana particle. [Prepared particle comparisons](../../mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md) · [PDG review of neutrino mixing and oscillations](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-neutrino-mixing.pdf)

## Registered source, baselines and effort

The path uses ports \(0,1,8,3\) on one 12-port cell. Its successive endpoints have graph distances 1, 2 and 3 from port 0. Each accepted Interval Echo bit services one ordered seam. Each lab reads its public tape and checks the traveller count against the reunion count. Trials use the same real \(Q_p=0\) registration at both endpoints. A source delivers one of six anonymously coded preparations in sector 0. The ordinary tags form three orthonormal complex vectors and the conjugate bank uses their complex conjugates. The source-off stock and every waiting receiver are uniform in sector 0. The complete three-outcome detector records include refusals of the nominated tag. [Registered law](../../../candidate_laws/mamenas_visser/SPEC.md) · [Executable source, chart and detectors](__main__.py)

The source axes are columns of \(R_{23}(0.66)R_{13}(0.35,0.95)R_{12}(0.56)\), with angles in radians. The complex phase belongs to the 13 rotation. These numerical settings are apparatus inputs. Each observer records three independent SWAP banks on calibration stocks and publishes a squared mismatch at each seam. Every pure tag has purity one and overlap \(1/3\) with the uniform waiting triplet. The first edge therefore has expected raw squared mismatch \(2/3\) for every tag. Both stocks at each subsequent edge are uniform on the native calibration tape and have expected raw mismatch zero. The independently measured source-off baseline has expected raw mismatch zero throughout. Readers retain the raw estimates for the effort comparison and clip each published service setting to the physical range \([0,2]\).

| Sum of source-minus-blank squared mismatches through three accepted bookings | Lab A | Lab B |
| --- | --- | --- |
| Estimate | 0.66575 | 0.67275 |
| Simultaneous interval, outward-rounded | [0.63596, 0.69555] | [0.64296, 0.70254] |

These sums measure repair activity in mismatch units. Every tag and every energy-dial setting uses the same conditional distribution of public activity. There is a direct finite implication for distant observers. On a fixed tape, the native channel acts locally at each endpoint. Every registered turn preserves the uniform target triplet. The public tape's conditional probabilities also agree for all source tags by the same purity and overlap calculation. Induction over the three bookings therefore gives the same distant tag probabilities, even when the observer uses the tape to set their analyzer. The tested source can rotate at its own address throughout this comparison. The largest measured native source-on/off tag difference at the receivers is 0.210 percentage points, with a simultaneous upper bound of 0.707 points. Other preparations can change public booking probabilities and thereby transmit a classical signal. [Independent-stock experiment](../../mamenas_visser/README.md) · [Native and source-off records](results.json)

## What the two controls resolve

Both controls use the measured source tape and the same receivers as the native arm. A complete SWAP between the endpoints after each native turn carries the source to the next station. A receiver aligns its frame with the accumulated published rotations along that path. The SWAP-only arm then returns the original tag at every distance. The second control places a coherent phase plate after each SWAP. In the travelling frame it performs
\[
D(E)=\operatorname{diag}\bigl(\exp[-i d_j/(2E)]\bigr),
\qquad (d_0,d_1,d_2)=(0,0.8,1.9).
\]
One link is the length unit. \(E=1,2\) are calibrated *settings of the plate*. The route, the \(1/E\) rule and the offsets are supplied. Consequently the control tests the ability to recover a mass-squared-difference signal in apparatus units. A physical determination would require independently calibrated flight lengths, neutrino energies and weak vertices.

Each lab measures its two relative phases using separate Ramsey stocks at the first receiver and \(E=1\). A source interferes mode \(j\) with mode 0, for \(j=1,2\). Each of two analyzer settings produces counts for positive, negative and complementary outcomes. The signed means give the real and imaginary parts of the coherence. The estimator reads \(2\operatorname{atan2}(y,x)\) on the stated branch \(|d_j-d_0|<2\pi\). If the confidence disk includes the origin it leaves the phase unresolved. The control discriminates an unresolved phase from a resolved phase consistent with zero.

| First receiver | Lab A, \(d_1-d_0\) | Lab A, \(d_2-d_0\) | Lab B, \(d_1-d_0\) | Lab B, \(d_2-d_0\) |
| --- | --- | --- | --- | --- |
| Native service | Unresolved | Unresolved | Unresolved | Unresolved |
| Supplied SWAP | 0.00105 | 0.00138 | −0.00269 | −0.00158 |
| Supplied SWAP and phase plate | 0.80216 [0.78811, 0.81620] | 1.89950 [1.88546, 1.91355] | 0.79965 [0.78559, 0.81370] | 1.90085 [1.88681, 1.91488] |

The native visibility bounds are below 0.0090 for all four comparisons. All four SWAP-only splitting intervals include zero. The independent flavour-tag detectors use fresh stocks for every distance, energy setting, source tag and conjugate frame. Fitting only the two Ramsey phases predicts every held three-tag probability within 0.198 percentage points in lab A and 0.123 points in lab B. The two distinct settings with \(L/E=1\) reproduce one another within 0.141 points across all tag channels. At \(L/E=3\) the ordinary and conjugate controls have a maximum tag-probability difference of 35.30 points in A and 35.33 points in B. That difference is attributable to the supplied complex mixing, phase and transport. The native tag probabilities remain equal.

An absolute offset is invisible in this entire single-particle experiment. Replacing \(d_j\) by \(d_j+C\) multiplies the transported amplitude by \(\exp[-iCL/(2E)]\). Every measured tag and Ramsey probability is invariant. The replay checks all source tags at both settings and all three distances after adding 4 to all three offsets. Absolute neutrino mass, energy ordering in the native material and electric or charged-lepton identification require other measurements.

## Counting and replay

Every terminal or SWAP bank uses \(2^{20}\) draws. Two-sided Hoeffding intervals and a union bound cover the 930 individual probability, signed-mean and effort comparisons simultaneously at 99% or better, using an upper allowance of 2,048 comparisons. The probability radius is 0.002483, rounded upwards. A signed-mean radius is twice that. The effort difference uses two independent three-bank estimates at each edge with squared ranges summing to \(48L\) before division by the bank size. The Ramsey confidence disk and the \(L/E\) phase factor propagate the counting uncertainty to the held probability forecasts. [Detector receipt](results.json) · [Independent joint-SWAP, baseline, mass-offset and coverage checks](test_neutrinos.py)

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.neutrinos --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/neutrinos/test_neutrinos.py
~~~

