# What colour-singlet work records can determine about quark masses

Two simulated labs resolved **25 of 25 held pair energies each** after fitting 11 other channels. A separate control shifted one held line from **18 to 21** meter spacings at the same booked repair cost. These energies belong to a supplied two-site production apparatus. On the same material, the registered Mamenas–Visser service alone produced **zero meter discharges** across all four sector combinations and 26 tunings. The simultaneous upper bound on discharge probability in each native setting is **0.000419**. [Full detector counts, bookings and fits](results.json)

| Shared reading | Lab A | Lab B |
| --- | ---: | ---: |
| One meter spacing, radians per accepted tick | 0.99942 [0.99218, 1.00666] | 0.99987 [0.99263, 1.00711] |
| Total booked squared contrast, ten seam visits | 6.66676 | 6.65024 |
| Held singlet lines recovered on the prescribed integer grid | 25/25 | 25/25 |
| Largest continuous half-width across the 36 additive lines, in meter spacings | 0.32210 | 0.32446 |
| Smallest lower bound on singlet fidelity conditional on a discharge at those lines | 0.93812 | 0.93767 |
| Held ratio \(E_{CE}/E_{AA}\), continuous interval | 3 [2.7996, 3.2227] | 3 [2.7969, 3.2261] |

The intervals in the table are rounded outwards and have at least 99% simultaneous counting coverage under the stated apparatus. An integer line index is identified within the designed grid. The continuous bounds allow an off-grid gap. A meter spacing and a public clock tick fix the model units. A conversion to electronvolts would require a physical calibration of that same apparatus.

## Which joint records carry the energy

Each lab uses five accepted ticks from its own recorded Interval Echo history. On every accepted tick, Mamenas–Visser services the disjoint seams (0,1) and (3,4) at their frozen, independently measured contrasts. Ports 0 and 3 carry the enrolled pair. Each port has a sector-conditioned, uniformly mixed three-colour marginal. Its booking partner occupies the opposite sector, giving theoretical squared contrast \(2/3\). Separate same-sector stocks give the zero-contrast reference. Every energy dial and control uses the same realized ten bookings within a lab. The labs use separate terminal detector draws and different local colour frames. [Clock histories](../../../mamenas_visser/clock_records.json) · [Native service](../../../../candidate_laws/mamenas_visser/candidate.py)

The pair starts in an equal classical mixture of the three orthogonal products \(B_j=|j,j+1\bmod 3\rangle\). The source retains the private preparation tag \(j\). The target \(S=3^{-1/2}\sum_j|j,j\rangle\) is orthogonal to every \(B_j\) and has the same one-port marginals. The supplied work apparatus couples \(|B_j,\mathrm{charged}\rangle\) to \(|S,\mathrm{depleted}\rangle\) within each private tag branch. Detectors receive the common frame calibration, the meter reading and local colour outcomes. They have no access to \(j\) or the dial costs. The Hamiltonian in the two enrolled levels, expressed in units of one meter spacing \(\epsilon\), is

\[
H/\epsilon=\begin{pmatrix}\ell&g\\g&\Delta\end{pmatrix},
\qquad g=0.16,\quad \ell=1,\ldots,26.
\]

The meter has an integer stack of identical prescribed energy spacings. An independent one-unit Ramsey reference runs for one accepted tick on 1,048,576 copies per detector quadrature per lab. The phase is decoded on the enrolled \(0<\epsilon \tau/\hbar<\pi/2\) branch. The designed center is one radian per tick. Five ticks of the supplied coupling in the tracked local frames give discharge probability

\[
p_\ell=\frac{4g^2}{(\ell-\Delta)^2+4g^2}
\sin^2\!\left(\frac{5}{2}\sqrt{(\ell-\Delta)^2+4g^2}\right).
\]

At resonance the two enrolled levels have equal bare total energy and their coupling preserves it. For detuned pulses the switching apparatus can exchange energy. The regression test evolves all 18 colour-and-meter levels using the registered native rotations at each tick. It checks both work outcomes and both colour outcomes against this reduction on and off resonance. [Executable](./__main__.py) · [Instrument and native-frame checks](test_spectrum.py)

For each tuning each lab takes 8,192 independent joint readings in each of four bases. A result records the charged/depleted meter and agreement/disagreement of the local colours. If \(P^m_j\) denotes effect \(j\) in basis \(m\), the finite identity \(\sum_{mj} P^m_j\otimes\overline{P^m_j}=I+3P_S\) gives the joint singlet weight

\[
W=\frac{\sum_m \Pr(\mathrm{depleted,\ equal}\mid m)-\Pr(\mathrm{depleted})}{3}.
\]

The fixed grid decision requires the lower confidence bound on \(W\) to exceed 0.30. For the supplied singlet transition \(p_\Delta=0.5146\) to four decimals and every other integer tuning has \(p_\ell<0.093\). A lower bound \(p_L>0\) on the discharge probability also gives \(|\ell-\Delta|\leq 2g\sqrt{1/p_L-1}\) at a chosen peak. The work probability is basis-independent. Exact pooled binomial bounds for the meter, Hoeffding bounds for the colour estimator, bookings and Ramsey quadratures share a Bonferroni budget over 4,484 reported elementary bounds. Choosing a peak from the observed grid and comparing multiple dial assignments preserves that coverage. [Finite equal-tag identity](../../../mamenas_visser_defect_catalogue/particle_search/ColourReadout.lean) · [Raw work and colour outcomes](results.json)

The dephasing control measures one local colour coordinate after the work transfer and discards that result. Both labs read the meter line at 18. The conditional trace fidelities are [0.2898, 0.3826] and [0.2874, 0.3794], consistent with the ideal classically correlated mixture value \(1/3\). Neither lab accepts a joint singlet line at any tuning. A spent meter alone can count events whose recorded colour correlations came from a separable source. In the native arm the meter is decoupled. Its zero discharges apply to this instrument and preparation. Spontaneous bound-state formation on a sphere calls for a native production and readout experiment.

## Which mass combinations can be identified

The source builder sets 36 pair gaps \(E_{ij}=a_i+\bar a_j\) for six anonymous settings on each leg, A through F. A–C share the marked probe preparation and D–F the unmarked one. Each conjugate uses the complementary sector of its own nominal dial. The decoder extracts \(E_{AA}\), the five independent \(E_{iA}-E_{AA}\) and the five independent \(E_{Aj}-E_{AA}\) from the calibration bank. Its prediction for every held pair is \(E_{iA}+E_{Aj}-E_{AA}\). Both labs obtain a baseline of 6 and the following differences, in meter spacings.

| Leg relative to its A setting | A | B | C | D | E | F |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Probe | 0 | 4 | 9 | 1 | 3 | 7 |
| Conjugate | 0 | 5 | 8 | −2 | 3 | 6 |

On the nominal source the training records predict \(E_{CE}=18\) and \(E_{CE}/E_{AA}=3\). Both labs resolve 18 on the held nominal bank. A blind contact energy on that pair gives 21 with identical bookings, so the same prediction fails by three resolved meter units. A second blind control adds one unit to every probe cost and subtracts one from every conjugate cost. Both labs recover 18 on its independently measured CE bank. [Training fits, held residuals and source keys](results.json)

The 36-by-12 incidence matrix has rank 11. Any invisible perturbation must obey \(\delta a_i+\delta\bar a_j=0\) for all \(i,j\), hence all \(\delta a_i=\lambda\) and all \(\delta\bar a_j=-\lambda\). The entire set of work and colour probabilities is exactly invariant under this change. With unknown binding contributions \(V_{ij}\), the measured quantity is \(a_i+\bar a_j+V_{ij}\). Each individual row or column shift can be absorbed into \(V_{ij}\). Four-line differences \(E_{ij}-E_{iA}-E_{Aj}+E_{AA}\) detect the nonadditive part of \(V\). Their vanishing cannot resolve an additive part of \(V\). This is the precise dependence on the assumed additive production model. [Rank, interaction and offset checks](test_spectrum.py)

There is an additional obstruction for the native instrument. For each sharp outcome \(K_k\), replacing it with \(e^{i\phi_k}K_k\) preserves its complete recorded output \(K_k\rho K_k^\dagger\). The finite branch theorem extends this equality to every event in an adaptive native public history. The numerical check covers all four branch maps for 36 offset pairs on a coherent input, with a maximum operator discrepancy bounded by \(10^{-15}\). A setting that enters only as such an offset is unobservable by this event grammar. The positive work test explicitly supplies a coherent occupation change that couples the two costs. A gap difference with identical repair bookings rules out inferring these supplied energies from the public contrast sum alone. [Finite branch theorem](../../../../candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean)

## Standard Model comparison

An identified meson and its antiparticle have equal vacuum rest masses under CPT symmetry. If two apparatus dials really made a conjugate pair and used energy-equivalent references, their formation gaps could be tested against that equality. Take BD and DB as a proposed pairing. Both channels were held out of the additive fit. Each lab resolves **8 and 12**. The measured difference \(E_{DB}-E_{BD}\) lies in [3.3603, 4.6397] and [3.3584, 4.6416] respectively when the integer assumption is relaxed. Even allowing every tag-preserving reassignment of the conjugate dials, each of the \(3!3!=36\) matches has at least one mirror pair separated by at least **3.3584** continuously allowed meter units in both labs. An interpretation of these particular asymmetric control gaps as charge-conjugate vacuum masses consequently fails. The discrepancy diagnoses the supplied source and reference. A test of physical CPT would require an established particle/antiparticle map and a common rest-energy reference. [Conservation-law tests, Particle Data Group](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf) · [All pair comparisons](results.json)

The calibrated trace singlet is invariant under a common \(U\otimes\bar U\) change of colour chart for any \(U\in SU(3)\). The native \(Q_p=0\) turns have real antisymmetric generators and belong to \(SO(3)\) on each triplet. The first-order turn generators across 30 cell seams span three real directions in either sector. A local \(SU(3)\) colour gauge interaction has eight generators and requires a physical response to colour transport. Chart invariance of a prepared singlet and sensitivity to an external joint production gate establish properties of those instruments. A gluon-mediated binding interpretation requires singlet production or scattering with a calibrated native interaction. [Native generators and chart test](test_spectrum.py) · [Recorded eight-component colour comparison](../../../mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md) · [Quantum chromodynamics, Particle Data Group](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf)

The native marked assignment stays tied among **up, charm and top**, with their antiquarks, and the unmarked assignment stays tied among **down, strange and bottom**, with their antiquarks. Those signs were measured relative to marked-face reference material. The source's distinct dial costs carry neither measured weak flavour nor physical electric charge. Converting singlet observables to individual Standard Model quark mass parameters requires a calibrated physical source, a binding calculation or an independently validated extraction, and a specified mass convention and scale where applicable. [Material-sign and precession records](../README.md) · [Quark mass definitions, Particle Data Group](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-quark-masses.pdf)

From the repository root, reproduce and check the records with the following commands.

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.quarks.mass --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/quarks
~~~
