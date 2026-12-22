# What mass can observers infer from the charged daughter alone?

Each simulated station recorded the energy of a charged daughter A, B or C while the neutral excitation escaped unread. All **60** flavour-specific pass probabilities forecast from independent flight and source-tag data fell within the measured counting intervals. The largest difference of point estimates was 0.000118 per start. The charged-side spectra distinguished two sets of absolute masses with precisely the same oscillation phases. An independent endpoint measurement of flavour content rules out a physical electron-flavour assignment for **all three tags** on this normal-ordered construction. [Protocol](PROTOCOL.md) · [Counts and inferred intervals](results.json) · [Independent guide masses and input scales](../../../../../experiments/mamenas_visser_family_measurements/neutrinos/mass/README.md)

| Charged tag | Endpoint effective mass, low triplet, meV, A / B labs | Raised triplet, meV, A / B labs | Heavy mass-slot fraction measured independently at the charged side |
| --- | --- | --- | --- |
| A | 7.660 / 7.660 | 12.362 / 12.364 | 0.07191 / 0.07181 |
| B | 10.924 / 10.925 | 14.610 / 14.613 | 0.37766 / 0.37754 |
| C | 12.131 / 12.133 | 15.534 / 15.537 | 0.55069 / 0.55078 |

Energy units use the published solar splitting alone. If A were the electron partner, the low and raised mass envelopes would be 7.03–8.30 and 11.65–13.09 meV. Both lie below KATRIN’s 0.45 eV direct kinematic bound at 90% confidence. That upper limit admits either apparatus. A mass assignment also predicts which neutral mass modes an identified charged lepton can couple to. [KATRIN Collaboration, 259-day beta-endpoint measurement](https://doi.org/10.1126/science.adq9592)

## Which of these three tags could be electron flavour?

At missing-energy cuts 0.90 and 1.30, each lab measured the passing probability of three independent pure neutral mass standards before opening an unknown charged tag. The lower cut admits only the lightest mode. The second admits two modes. Positivity and a unit weight sum, together with the six pure-standard intervals, bound all three weights from the charged-side counts alone. All three held forecasts at a third cut of 1.90 admitted the observed reading in each laboratory. This assay had no access to the phase choices or amplitudes in the supplied mixing matrix. It included every observed zero and its error bound. Each elementary bank uses 2³⁶ independent simulated starts. [Frozen mixture test](MIXING_PROTOCOL.md) · [Inference from counted standards](__main__.py)

The smallest lower bound on the heavy component was 0.06264 across both labs. Daya Bay's 3,158-day neutron-capture-on-gadolinium data give sin²(2θ₁₃) = 0.0851 ± 0.0024. On the measured small-angle branch the corresponding physical electron-flavour fraction is |Ue3|² = 0.02175. Mapping three times the quoted error gives 0.01987–0.02364. Under the tested normal ordering, no permutation of A, B and C places a measured fraction in that band. Electron, muon and tau names would require their corresponding identified physical charged partners. The six chosen seam bookings and the specified charged vertex localize the failure to a particular experiment. [Daya Bay final nGd oscillation measurements](https://doi.org/10.1103/PhysRevLett.130.161802)

## How do the two observers read an endpoint?

Each source supplies a heavy recoil reservoir with calibrated available energy E₀ = 8 in chart units and an ideal emission isometry. For a selected charged tag α it launches a neutral mode i at momentum **p** with amplitude Uᵢα/√M, leaving a charged-side energy E₀−Eᵢ(**p**). Different outgoing mass and momentum labels are orthogonal. Tracing over that unobserved side therefore gives a mixture with weights |Uᵢα|². The two station readers require only a daughter coincidence and a comparison of its energy to a retarding threshold. The 257 threshold offsets span ±0.06 around each requested window. Known charged inputs test the threshold calibration on either side of its centre. The fixed source and reservoir supply the ion's compensating charge and unobserved balancing momentum. This kinematic experiment does not implement the many-body tritium matrix element, molecular final states or electron response of KATRIN.

The neutral guide takes its six calibrated rest rotations from actual registered seam Kraus columns. Forward and reverse axis orders give a palindromic two-tick update on the supplied cubic chart. On its positive branch,

$$
\cos(2\,\delta t\,E_i(\mathbf p)) =
\cos(2\,\delta t\,m_i)\prod_{j=1}^3 \cos(2\,\delta t\,p_j).
$$

Indeed, when A and B anticommute and A²=I, exp(−itA) B exp(−itA) = B. Starting from the innermost doubled translation and applying this identity to each enclosing factor leaves the product of cosines as the scalar part. Its other terms are imaginary multiples of mutually anticommuting matrices. The forward and reverse product thus has two equal eigenfrequencies on each energy branch. Direct multiplication of the underlying four-dimensional updates, on signed windings and at the cube corners, verifies the instrument. The field enrollment uses 65³ distinguishable momentum modes. Their ordered winding components are −32 through 32 on a chart of side 2048 at tick and site spacing 1/32. Finite discrete thresholds are applied to every mode with its exact multiplicity. The charged-daughter projection sums the passing modes. Its low-momentum continuum expression with a constant weak density per momentum volume is proportional to the usual integrated phase-space factor $[w^2-m_i^2]_+^{3/2}$. No continuum approximation enters the reported counts. [Native rest rotations and field chart](../../../../../experiments/mamenas_visser/CLOCK_FIELD.md) · [Matrix, mode-count and receiver tests](test_endpoint.py)

Independent flight mass intervals and measured near-tag fractions predict all five windows for every tag. A 2.05 missing-energy cut passed 8.846%/8.845% of the low-spectrum starts after averaging equally over the three tags and 5.039%/5.035% on the raised spectrum. The finite implication follows because summing all three flavour probabilities gives unit weight to each mass slot. Keeping the relative squared gaps from the lower flight triplet and inverting just this pooled cut gives squared base offsets 0.2507/0.2507 and 1.2499/1.2507 chart units. Every individual tag at the four other cuts admits the resulting forecasts. On the on-site control with the guide translations disabled, all starts pass the 2.05 cut. Cutting the emission vertex removes all daughter coincidences. Interchanging the A and B emission tags changes the lower triplet's A rate at 1.25 from about 1.72% to 0.83%. Using conjugate amplitudes preserves the endpoint probabilities because the escaping mass is unobserved. [Finite unitarity and shift identities](Endpoint.lean) · [Charged-side banks and controls](results.json)

The flavour-dependent effective squared mass is Σᵢ|Uᵢα|²mᵢ². This moment describes an unresolved endpoint in its kinematic regime. The five resolved finite-window rates in this experiment use the entire distribution of masses. A common shift in all squared masses changes the moment by that shift, while any phase observable using only differences keeps its value. The source-tag, endpoint and flight intervals are propagated separately. The joint simulation confidence is at least 98% for the endpoint–flight comparison. The physical solar-fit range and KATRIN limit retain their own coverage conventions. Independently of the endpoint and mixing discrepancies, the two programmed spectra gave an atmospheric splitting near 1.79×10⁻⁴ eV² on the solar scale, outside the physical comparison near 2.51×10⁻³ eV². The endpoint construction supplies an additional mass meter for the two guide programs. [Scale and atmospheric check](../../../../../experiments/mamenas_visser_family_measurements/neutrinos/mass/README.md)

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.neutrino --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/observer_metrology/neutrino
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/neutrino/Endpoint.lean)
```
