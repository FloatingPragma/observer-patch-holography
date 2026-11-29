# Do independent matter currents predict the W and Z mass ratio?

Two simulated observers measured nearly the same **W/Z pole ratio of 0.8800** in two versions of the earlier two-endpoint assignment. What separated the assignments was the nominally neutral matter probe. Weighting the hypercharge direction by √2 in the mass form alone produced a signed photon coupling of **0.0300–0.0312** to that probe. Applying the same weight to the matter current restored cancellation, with a simultaneous absolute bound of **0.00060**. Only the common weighting also recovered consistency between the independently read charged/neutral currents and the poles. [Frozen protocol](PROTOCOL.md) · [All counts and intervals](results.json)

| Preparation | W/Z from standing lines | W/Z from matter currents | Squared ratio of the two, ρ | Leptonic sin²θ |
| --- | ---: | ---: | ---: | ---: |
| Original fitted rates | 0.9338–0.9347 | 0.9305–0.9382 | 0.9909–1.0087 | 0.1255–0.1292 |
| Two-endpoint weighting in the poles alone | 0.8796–0.8804 | 0.9379–0.9468 | 0.8632–0.8808 | 0.1690–0.1729 |
| Same weighting in poles and currents | 0.8796–0.8804 | 0.8762–0.8836 | 0.9912–1.0094 | 0.2235–0.2277 |
| Source trace tag drives all mass rows up 25% | 0.9339–0.9346 | 0.9303–0.9380 | 0.9914–1.0090 | 0.1254–0.1290 |
| Source trace tag drives only charged mass rows up 25% | 1.1673–1.1683 | 0.9302–0.9386 | 1.5472–1.5772 | 0.1253–0.1288 |

The displayed ranges enclose both stations' simultaneous counting intervals at the fixed material settings. A fresh absorber measures both charged transitions, the Z coupling to a neutral left, charged left and charged right probe, and the photon on those same three preparations. Each bank records a refused scalar preparation, an incorrect scalar tag, and both signed outcomes on the enrolled tag. A source filter succeeds with probability one ninth. Every setting has 1,073,741,824 original simulated starts, sampled as multinomial aggregates. Its conditional precision uses the actual accepted denominator. The archive's clock tapes reached the 32nd accepted word at opportunities 85 and 67. [Level-13 scalar preparation](../../../../../experiments/mamenas_visser_family_measurements/family_discriminators/scalar_boson/README.md) · [Field and matter vertices](../../../../../experiments/mamenas_visser_family_measurements/particle_properties/bosons/README.md)

### What distinguishes the two assignments

The two rates from the 0.64 squared-mismatch seam scan set g = 0.4382743 and y = 0.1672749. Write a and b for the factors multiplying y in the pole and current programs, and n = √(g²+a²y²). The photon's neutral-matter vertex is exactly (a−b)gy/(2n) on the declared left doublet. The signed sine amplitude of that coupling is measured on the calibrated branch, and the two stations independently invert the sine. The algebra proves that neutral cancellation requires a = b on this construction when g and y are nonzero. The measured dark channel therefore discriminates how the extra endpoint may enter the tree-level interpretation. A coupling on a neutral matter target and the electrical charge of a field quantum are separate measurements. [Finite neutral-cancellation identities](CurrentPole.lean) · [Earlier endpoint-variance measurement](../../../../../experiments/mamenas_visser_family_measurements/gauge_bosons/mass/README.md)

With common weighting the independently measured charged transition jW and neutral jZν give a current ratio |jW|/(√2 |jZν|). The lepton angle uses other signed measurements, jZR/[2(jZR−jZL)]. Dividing the *squared pole ratio* by the squared charged-to-neutral ratio gives ρ. An ordinary common radial change cancels in the pole ratio and preserves the vertices. The charged-only intervention enters quadratically. The two targets use the previously defined matter action and electroweak mass form. Agreement closes the ratio on those coupled instruments. [Finite weak action](../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Finite mass form](../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

### Current exchange at independently selected momenta

Independent experiments now compare the labels of both particles at the lighter resonance and test the response of a neutral receiver to opposite source handedness at the heavier one. The native full seam menu has an exact classification of every conserved one-port charge that can enter those comparisons. [W charge exchange](w_resonance/README.md) · [Z resonance discrimination](z_resonance/README.md) · [Conserved charge meters](../conserved_charge/README.md)

A source and its inverse absorber act on distinct matter probes through the same selected channel. A previously unused clock coin chooses a time from 0 through 32 words, with a recorded timeout probability of 0.00000910. The signed return after both vertices is |sin j|² times the measured material-block cosine return. This measures a finite time-weighted current response at winding zero and +2. It uses the actual Hamiltonian evolution at all offered delays. Its interpretation as an exchange response is restricted to the declared normalized Fourier probes, sealed auxiliary flags and this delay distribution.

At zero winding the original W response was **0.0371–0.0383**, and the radial tag lowered it to **0.0279–0.0290**, in both observers' rounded intervals. The Z response moved from **0.0195–0.0208** to **0.0144–0.0156**. Raising only the charged poles left the Z response at **0.0195–0.0208**. A separate frequency and single-current calibration forecast all 80 two-vertex intervals across two momenta, four probes, five settings and both stations. The charged-only and common radial shifts therefore have distinct matter consequences even when the same initial scalar tag is read. The field-matter program supplies both links. A dynamical scalar excitation acquiring them through native service remains an open premise. [Time distributions, actual denominators and forecasts](results.json) · [Forward simulation and reduction](__main__.py)

### Comparison with continuum measurements

The 2026 Particle Data Group lists W/Z = 0.88136 ± 0.00015. CMS measured an effective leptonic sin²θ of 0.23157 ± 0.00031 through Drell–Yan forward–backward asymmetry. On the fixed weighted settings the mass ratio and independently read lepton angle both lie below these targets. Propagating the original material-rate intervals allows 0.2191–0.2322 for the weighted tree-level angle, including the central CMS number. The unweighted interval is 0.1230–0.1314. The physical effective angle includes radiative corrections and its definition differs from a pole-defined angle. A physical comparison at that precision requires a common clock, matter current and radiative matching. The baseline two-endpoint variance under native repair is measured. Its interpretation as a common pole and current normalization is still an additional model assumption. [2026 gauge-boson table](https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf) · [CMS dilepton measurement](https://arxiv.org/abs/2408.07622) · [PDG electroweak review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-standard-model.pdf)

From the repository root run the following commands.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.weak --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak/CurrentPole.lean)
```

