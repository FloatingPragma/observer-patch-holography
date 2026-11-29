# Which lepton properties belong to the measured sources?

Two laboratories compared the actual three cyclic-output preparations from the charged-lepton experiment with the three anonymous launch tags from the neutrino experiment, including their complex conjugates. These twelve first-sector stocks all produce the same signed response at a neighboring native charge pointer, consistent with zero. All twelve produce a resolved change under at least one of eight separately supplied first-sector colour pulses. The four returned second-sector excitations on which recoil was measured show the opposite pattern under the same colour instrument. [Properties for all six lepton targets](atlas.json) · [New first-sector detector counts](results.json) · [Four independently weighed sources and controls](../../electron_prediction/identity/README.md)

| First-sector stock | Signed neighboring response in positive-reference units, envelope over both labs and conjugates | Strongest supplied colour pulse, minimum 99% lower bound | Mean leakage from a fixed line under the five native currents, interval envelope |
| --- | --- | --- | --- |
| Light cyclic output | [−0.00822, 0.00766] | 77.93% | 43.28–43.89% |
| Middle cyclic output | [−0.00743, 0.00830] | 74.44% | 45.49–46.12% |
| Heavy cyclic output | [−0.00902, 0.00800] | 76.33% | 35.05–35.66% |
| Neutral tag A | [−0.00838, 0.00830] | 72.00% | 41.86–42.43% |
| Neutral tag B | [−0.00841, 0.00861] | 62.87% | 43.65–44.26% |
| Neutral tag C | [−0.00809, 0.00830] | 73.72% | 30.87–31.48% |

The cyclic inputs are the postselected projectors of the published geometric pulse at its measured contrast. The tags A, B and C are the original calibrated source axes. The opposite-sector neighbor, signed reference, five actual source-port seams and spatial chart stay fixed across all twelve stocks. Each observer uses \(2^{20}\) simulated starts per bank, with simultaneous 99% counting coverage. The five-turn leakage gives an internal current response. The closed spatial-vector commutator on these same inputs gives contrast +1, lower bound 0.99452; its coherent path comparison is supplied. A signed spatial helicity or half-integer spin has no independent native measurement on these sources. [Source and receivers](__main__.py) · [Spatial and weak handedness controls](../../assignments/leptons/README.md)

For colour, each pulse is \(\operatorname{diag}(\exp[-i\pi T_a/2],I_3)\) for one normalized traceless Gell-Mann generator. The detector asks whether the input survives. In the supplied colour dictionary the first sector transforms in the fundamental. The observed responses therefore disfavor assigning these first-sector cyclic and flavour tags to colourless leptons **on this embedding**. The registered \(Q_p=0\) menu instead has two real rotation triplets. Identifying the physical colour current on the same matter is an independent premise. The charge null has a different explanation: on opposite-sector stocks the native product channel and the distribution of its scalar booking leave the neighbor insensitive to all three launch tags. Independent positive and negative pointer standards test the sensitivity. [Gauge currents and their domains](../../gauge_symmetry/README.md) · [Calibrated neighboring charge pointer](../../electron_prediction/identity/README.md)

The mass evidence attaches to the preparation on which the clocks and recoil were read. The four returned circular states have different fitted chart masses; a port identification or energy calibration cannot supply its electric charge. The middle and heavy geometric cyclic intensities approach the charged-lepton hierarchy. Translating poles near 105.659416 and 1776.985003 MeV/\(c^2\) belong to a separate guide that explicitly installs the intensity-derived mass term. For the three neutral tags, two spectra with identical squared splittings give the same phase-only readings but different clocked fringe speeds. The one-input solar calibration for both underpredicts the atmospheric splitting by about a factor of 14. No charged-current family label was used to select a propagation mass. [Rest and recoil data](../../rest_mass/README.md) · [Charged spectra and intensity scales](../../charged_leptons/mass/README.md) · [Neutral splittings and absolute propagation masses](../../neutrinos/mass/README.md)

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.particle_properties.leptons --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/particle_properties/leptons
~~~

