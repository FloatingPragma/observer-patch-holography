# Neutral propagation masses from two observers’ clock and position records

Two simulated observers resolve a common shift in the **absolute squared masses** of three supplied Mamenas–Visser propagation modes. The phase-only flavour experiment is exactly insensitive to this shift. The new measurement uses the distance an interference fringe travels in 64 accepted clock ticks relative to a separately measured zero-booking reference. **When one physical neutrino splitting sets the scale, both prepared spectra fail the independent atmospheric splitting test.** [Detector counts, fits and calibration](results.json) · [Phase-only flavour experiment](../README.md)

## One physical input and one held splitting

Use normal ordering and define \(\Delta m^2_{j1}=m_j^2-m_1^2\). Each reader fits three guide masses from position counts. The sole physical input is the NuFIT 6.1 solar best fit, \(7.537\times10^{-5}\) eV², with a \(3\sigma\) range of \([7.236,7.823]\times10^{-5}\) eV². Dividing it by the lower-offset triplet’s measured 21 splitting sets the same scale for both triplets in that lab. The withheld atmospheric 31 measurement is \(2.511\times10^{-3}\) eV² with a \(3\sigma\) range of \([2.450,2.576]\times10^{-3}\) eV². Both values use the IC24 fit with Super-Kamiokande atmospheric data. [NuFIT 6.1 parameter table](https://www.nu-fit.org/sites/default/files/v61.tbl-parameters.pdf) · [Calibration and interval calculation](calibration.py)

| Prepared spectrum | Lab A, predicted \(\Delta m^2_{31}\) in \(10^{-4}\) eV² | Lab B, same units |
| --- | --- | --- |
| Lower offset | 1.7895 [1.6029, 1.9909] | 1.7901 [1.6071, 1.9927] |
| Shifted offset | 1.7922 [1.5490, 2.0582] | 1.7925 [1.5555, 2.0673] |
| Held NuFIT measurement | **25.11 [24.50, 25.76]** | Same measurement |

Each prediction envelope propagates the solar range and the joint 99% simulated flight bounds, preserving the shared \(m_1^2\) in the lower triplet’s ratio. The NuFIT ranges are marginal intervals. This comparison assigns no combined likelihood or significance. The supplied splitting ratio is \(1.9/0.8=2.375\), compared with NuFIT’s 33.316. A common offset or change of units preserves this ratio. The disagreement applies to the prepared triplets. The Mamenas–Visser seam accepts other contrast settings.

## What moved, and what the readers inferred

The field apparatus supplies three independent coherent guides and a positive-frequency preparation on the axial slice of its three-dimensional walk. Each of 512 sites has spacing \(1/32\), as does each accepted tick in clock units with \(\hbar=c_{\rm null}=1\). Independent Interval Echo tapes take 152 and 123 scheduling opportunities to reach 64 accepted ticks. At release and at the clock cut each lab samples \(2^{27}\) positions. It measures both quadratures of an eight-site translation on separate stocks to resolve windings on the enrolled principal band \(-32<n<32\). The first two winding pairs \((1,2),(3,4)\) determine the mass. The third, \((5,7)\), tests the prediction. [Registered seam](../../../../candidate_laws/mamenas_visser/SPEC.md) · [Clock and field construction](../../../mamenas_visser/CLOCK_FIELD.md)

For an onsite phase gap \(g\), the alternating two-tick walk gives
\(\cos(2\delta\omega_n)=\cos(2g)\cos(4\pi n/512)\).
The release and terminal position histograms give the fringe displacement through the phase of their Fourier moments. Dividing by the measured null displacement gives the finite-difference frequency slope relative to the null slope. It decreases strictly with \(m=g/\delta\) for each enrolled pair on \(0\leq m\leq4\). The estimator receives anonymized detector counts and fits the mass without the source setpoint. These are measurements of fringe travel on freshly prepared ensembles. [Reader and propagation code](__main__.py) · [Direct position-space check](test_mass.py)

| Supplied squared offset | Lab A masses in chart units | Lab B masses in chart units |
| --- | --- | --- |
| 0.25 | 0.5001, 1.0248, 1.4662 | 0.5009, 1.0252, 1.4667 |
| 1.25 | 1.1176, 1.4321, 1.7753 | 1.1190, 1.4316, 1.7763 |

Applying the solar scale gives roughly 4.86, 9.95 and 14.23 meV for the lower triplet and 10.85, 13.90 and 17.23 meV for the shifted triplet. These are conditional unit conversions for the two spectra that fail the atmospheric comparison.

The two labs bound the common squared shift by [0.96039, 1.04071] and [0.96255, 1.04304]. All held speeds agree with their forecasts within \(0.000351\,c_{\rm null}\). With the coherent translations disabled, position probabilities at each site are exactly preserved by the onsite service. For the sampled lowest guide every native speed interval contains zero, with absolute endpoints below \(0.00337\,c_{\rm null}\). This control provides no travelling mass estimate.

## Repair effort, flavour and gauge assignments

Every positive mode uses 64 bookings per station. The sum of their published squared mismatches \(\Phi\) ranges from 0.06046 to 0.75968, rounded. Each lab identifies a promised contrast from a seven-stock menu using independent pure-stock SWAP records of \(2^{29}\) trials per setting. On seam \((0,1)\), sector 0, the exact contrast forecast is \(m_\Phi=(\pi/5)\sqrt{0.654508497\,\Phi+0.163627124\,\Phi^2}/\delta\) with coefficients shown rounded. Using the raw SWAP counts predicts the position-derived masses within 0.00119 chart units. The elementary calibration, momentum and position bounds use a familywise error allowance of 1% across both labs. [Registered gate extraction](../../charged_leptons/__main__.py) · [Counts and uncertainty bounds](results.json)

Every anonymous source tag and its conjugate populates all three guides. The smallest observed fraction is 7.17%, rounded down. The masses therefore label propagation modes. All six assignments of the charged-lepton names to the tags remain compatible. A Standard Model active flavour requires the neutral member of a colour-singlet left-handed weak doublet and a charged-current record identifying its lepton partner. Here a singlet, a weak doublet and a colour-triplet weak doublet attached as uncoupled spectators give identical held position probabilities to \(10^{-14}\). Each measured effect acts as the identity on the spectator, so taking its trace eliminates the label. Gauge-response or tagged weak-vertex records would distinguish these alternatives. [PDG neutrino review, §§14.1–14.2](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-neutrino-mixing.pdf) · [Gauge and flavour controls](test_mass.py)

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.neutrinos.mass --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/neutrinos/mass/test_mass.py
~~~

