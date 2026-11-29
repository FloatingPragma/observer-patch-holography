# Which symmetries can observers read on a Mamenas–Visser cell?

Two simulated laboratories resolved **six independent seam responses** with the registered $Q_p=0$ setting and **eleven** when the gauge paper’s $Q_p$ was installed. An added coherent reference made a twelfth response observable in the second experiment. The two laboratories used the same carrier, sector projectors and oriented seams throughout. The formation archive at sphere levels 0–13 used the first setting. [Weak-response counts](tangent.json) · [Reference counts](reference.json) · [Candidate specification](../../../candidate_laws/mamenas_visser/SPEC.md)

## What the icosahedron determines

On the twelve port addresses the sixty proper rotations act as $A_5$. The five rotation classes have sizes 1, 15, 20, 12 and 12. They fix 12, 0, 0, 2 and 2 addresses respectively. The two address readers sampled a uniform population of committed single addresses and compared their labels in rotated charts. All ten counting intervals include the corresponding fixed-address fraction. The exact permutation character and the two inequivalent triplet characters give the multiplicity-one decomposition $1\oplus3\oplus3'\oplus5$. This distinguishes possible response families and leaves only one rotation-invariant port direction. Within a single irreducible copy, a mass operator that commutes with every carrier rotation is scalar by Schur’s lemma. Three different eigenmasses require a further family operator, coupling or symmetry breaking. [Characters and address counts](results.json) · [Finite fixed line](../../../../Lean/Screen/A5PortModule.lean) · [Rank-three family band](../../../../Lean/Screen/A5FamilyBand.lean)

The RER family-band theorem compares faithful bands inside its declared dimension window. With the graph Laplacian as the cost, $5-\sqrt5<6<5+\sqrt5$ selects a three-dimensional family space. All three vectors in that band have the same Laplacian eigenvalue. In the microphysics paper, a port potential also has exactly zero curl around each triangular face. A protected nontrivial flux therefore requires a measured link transport or curvature beyond a scalar contrast gradient. [Family-band theorem and cost assumptions](../../../../Lean/Screen/A5FamilyBand.lean) · [Microphysics, overlap transport and defect obligation](../../../../paper/screen_microphysics_and_observer_synchronization.tex)

The RER fixed-space theorem assumes a **faithful twelve-dimensional** map from the ports onto the complete reversible current, closure under commutators, and action of the carrier rotations by inner automorphisms of that same response. These premises and compact Lie classification force the algebra $\mathfrak u(1)\oplus\mathfrak{su}(2)\oplus\mathfrak{su}(3)$. The twelve-dimensional matrix realization in the paper is $\mathfrak u(3)\oplus\mathfrak{so}(3)$, with second triplet in the spin-one representation. Its connected matrix group is $U(3)\times SO(3)$. The global Standard Model quotient and spin-doublet matter require the separate five-dimensional lift. Relabelling the sixty charts tests covariance. Endogenous transport requires implementing the changes of chart with the same material response. [Gauge paper, finite-current theorem and matrix realization](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex) · [Exact matrix certificate](../../../../code/a5_closure/receipts/port_current_inner_reference.receipt.json) · [Source-only obstructions](../../../../Lean/Screen/PhysicalA5ForcingNoGo.lean)

## Applying the premise to the actual repair

| Port generator | Antipodally odd + even dimensions | Matrix current | Rank visible to the ordinary sector instrument |
| --- | ---: | --- | ---: |
| Registered $Q_p=0$ | $6+0$ | $\mathfrak{so}(3)\oplus\mathfrak{so}(3)$ | 6 |
| Gauge paper $Q_p$ | $6+6$ | $\mathfrak u(3)\oplus\mathfrak{so}(3)$ | 11 |
| Same $Q_p$ with its $I/12$ removed | $6+5$ | $\mathfrak{su}(3)\oplus\mathfrak{so}(3)$ | 11 |

In the archived setting antipodal currents have opposite signs. The two vector maps span the two inequivalent triplets. The gauge paper chooses $Q_p=v_pv_p^T/2-\|v_p\|^2 I/6+I/12$. The even traceless tensors span the five-dimensional component and the constant trace supplies the invariant line. The thirty mean seam currents span the port currents, since on a triangular face $D_a=\Gamma_{ab}+\Gamma_{ca}-\Gamma_{bc}$. On a sharp sector the conditional channel is unitary conjugation. Its tangent loses the scalar part of a block. These facts give exact upper bounds of six and eleven for the two ordinary menus. Computing all 66 brackets and all 720 port covariance identities on each specified current checks these identifications. [Current matrices and ranks](results.json) · [Registered port generators](../../../candidate_laws/mamenas_visser/candidate.py)

Each lab measured eleven linear or circular responses on each of thirty seams using separate zero-service and weak-service banks. A pure-stock SWAP booking gave $s=0.00200230549$. The empirical difference quotients, corrected for sampling and the finite service step, certify at least 6 and 11 independent infinitesimal directions respectively. The sixth singular values on the registered setting exceed 0.613 against a 0.094 error bound. The eleventh singular values for the paper setting exceed 0.612 against a 0.155 bound. Together with the algebraic upper bounds this closes the response rank on these menus. The lower bounds have simultaneous 99% counting coverage. The large synthetic cohorts ($2^{39}$ per probability) make the small derivative resolvable. They count fresh instrument simulations on one cell. [Count-only singular-value analysis](tangent.py) · [All weak exposures](tangent.json)

For the error bound write the conditional rotation as $\exp(sK+s^2L)$. Its conjugation acts by $\exp(s\,\mathrm{ad}K+s^2\,\mathrm{ad}L)$ on the Hilbert–Schmidt space. Both generators are skew-adjoint there. Integrating the unitary remainder bounds the error in a difference quotient by $s(\ell+(k+s\ell)^2/2)$ where $k=2\|K\|$ and $\ell=2\|L\|$. We add the simultaneous Hoeffding error of the two independently counted probabilities. The Frobenius norm of the entrywise allowances gives an upper bound on the operator norm, so Weyl’s inequality gives the reported lower ranks. For a larger turn with $\Phi=1.442608$, a linear $y$ launch followed by circular $yz$ detection gave signed excesses 0.14955 and 0.14931 with the paper current. All registered real-polarizer panels include zero, as real rotations require. [Polarization records](results.json)

## Reading the central direction

Removing $I/12$ from every $Q_p$ changes each first-sector Kraus operator by a scalar phase $e^{-i\theta s/12}$ when going from traceless to full. The second-sector operator is identical. Those factors cancel in every probability and conditional output for every ordinary finite branching history, even with adaptive classical bookings. Thus the full and traceless currents have identical native public records. The local matrix rank twelve alone cannot discharge the faithful observer-response premise for that instrument. [Finite branch theorem](../../../candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean)

We implemented a coherent bypass that shares the same outcome flag $k$ on both arms, with $P_k$ on one arm and $W P_k$ on the other. The pointer reads the imaginary part of the overlap. Averaged over all seams and a uniform sharp first triplet, its slope at $s=0$ is $-\pi/60=-0.052360$. The measured slopes were **−0.05359** [−0.05894, −0.04825] and **−0.05139** [−0.05673, −0.04604]. The traceless control and second triplet include zero throughout. These eight intervals have joint 99% coverage and include the finite-step truncation error. The constant seam direction annihilated by the eleven ordinary responses is visible with this specified phase reference. This yields a faithful twelve-direction tangent on the enlarged apparatus. Combining the separate 99% lower-rank and reference experiments gives at least 98% joint counting coverage by the union bound. Establishing endogenous overlap holonomy, complete physical controls and the global matter lift remains separate. [Controlled-path experiment](reference.py) · [Pointer records](reference.json)

## What can be grouped

On the RER exterior matter code the colour and weak Casimirs and the signed hypercharge distinguish the following multiplets. The fermion rows use left-handed fields, including charge conjugates. A colour singlet has the trivial colour representation.

| Multiplet | Colour | Weak | $6Y$ | Physical interpretation to test |
| --- | --- | --- | ---: | --- |
| $Q$ | $3$ | $2$ | 1 | One left-handed up/down-type pair per generation |
| $u^c$ | $\bar3$ | $1$ | −4 | Conjugate of the right-handed up-type quark |
| $d^c$ | $\bar3$ | $1$ | 2 | Conjugate of the right-handed down-type quark |
| $L$ | $1$ | $2$ | −3 | One left-handed neutrino and charged lepton per generation |
| $e^c$ | $1$ | $1$ | 6 | Conjugate of the right-handed charged lepton |
| $H$ | $1$ | $2$ | 3 | Electroweak scalar before symmetry breaking |
| $G,W,B$ | $8,1,1$ | $1,3,1$ | 0 | Eight colour currents, three weak currents, one hypercharge current |

The charged weak fields are the two charged combinations of the weak currents. The photon and Z require the neutral weak and hypercharge mixing measurement. The model’s weak vector triplet does not supply a spinor doublet. Electron, muon and tau share the same gauge representation, as do successive generations of up-type and down-type quarks. A rank-three geometric band alone assigns none of their three masses. The $\mathbb Z_6$ centre class tests colour triality and weak parity. The prepared colour singlet and octet can share a centre class. A proton and a neutron both pass the same three-colour singlet witness. Family couplings, weak currents or production and recoil records resolve the residual ties. [Exterior code and centre classes](../../../../code/defect_particle_classes/PROOF.md) · [Particle theorem and assumptions](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex) · [Charged-mass experiment](../charged_leptons/mass/README.md) · [Gauge-boson experiment](../gauge_bosons/mass/README.md) · [Nucleon experiment](../nucleons/mass/README.md)

## Does supplying the five current directions produce the lepton mass ratios?

We kept the charged-family clock protocol fixed across the two settings. On each of twelve ports, 31 nonempty masks choose which of five consecutive incident seam appointments are served at $\Phi=2$. For each mask and sector the reader can prepare two of the three eigenmodes, repeat the word, and detect the signed in-phase and quadrature fringe. We enumerated **2,232 addressed transitions per setting**, including coincident frequencies; all principal gaps were positive. Two independent readers measured the extremal lines, with a separate coarse reading to resolve the multi-cycle phase.

| Setting | Lowest and highest line, radians per five appointments | Largest ratio on one common word | Largest ratio across this complete dictionary | Highest line with lowest anchored to electron |
| --- | --- | ---: | ---: | ---: |
| Registered $Q_p=0$ | 0.03475674, 3.12421428 | 89.8880 | 89.8880 | 45.93268 MeV |
| Gauge paper $Q_p$ | 0.32403510, 3.11025045 | 8.7298 | 9.59850 | 4.90482 MeV |

The observed 99% span intervals with the gauge-paper current are [9.5958, 9.6008] and [9.5959, 9.6010], rounded outwards. The registered current has an independent outward-rounded interval certificate for its full native dictionary. The quadrupole result uses a numerical finite enumeration and counted extremal checks. Adding the five current directions **narrows** this internal line range. The physical muon/electron ratio of 206.768 already exceeds both spans. These results apply to five-appointment clocked local transitions; extended bound objects and formation energies are different experiments. [Both spectra and counted extremes](lines.json) · [Spectrum and measurement program](lines.py) · [Charged-family comparison](../charged_leptons/mass/README.md) · [2026 PDG lepton masses](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## Replay

From the RER root run the following commands.

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.gauge_symmetry --check
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.gauge_symmetry.tangent --check
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.gauge_symmetry.reference --check
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.gauge_symmetry.lines --check
~~~

