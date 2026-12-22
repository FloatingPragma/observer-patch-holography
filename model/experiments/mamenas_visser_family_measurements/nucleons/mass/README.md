# What does it cost to separate a nucleon candidate?

Two simulated laboratories used the first one-mark and two-mark faces of level-13 cell 0. They measured two definitions of native repair effort and used the proton rest energy as the sole physical scale. **Both definitions overestimate the held neutron rest energy.** A separate battery experiment measures the work specific to joining the three ports. Replaying native Mamenas–Visser service on that face and on three independently serviced fragments gives the same joint operation. Adding a three-body attraction gives the two readers a resolvable, reversible breakup threshold. [Detector records](results.json) · [Executable apparatus](__main__.py) · [Source and face selection](../README.md)

## One proton anchor, one neutron comparison

Keep the original material reference with one mark. The two-mark face then has relative reading \(+1\), the proton candidate, and the one-mark face has relative reading \(0\), the neutron candidate. Their ports are \((0,10,11)\) and \((0,1,5)\) respectively. Each has 32 incident bookings across the same two sweeps and therefore has the same duration on a common clock. The second face, its material reference and both cost functions were fixed without optimizing agreement with the neutron. The empirical proton input is \(m_pc^2=938.27208943(29)\) MeV. The held values are \(m_nc^2=939.56542194(48)\) MeV and \((m_n-m_p)c^2=1.29333251(38)\) MeV. Parentheses give standard uncertainties in the last digits. [CODATA 2022 recommended values](https://physics.nist.gov/cuu/pdf/all.pdf)

| Energy-proportional quantity under test | Neutron/proton, labs A and B | Neutron energy from the proton anchor, MeV | Envelope of both 99% counting intervals, MeV |
| --- | --- | --- | --- |
| Sum of booked squared mismatch on incident contacts | 1.052580, 1.052569 | 987.607, 987.596 | 986.00–989.21 |
| Sum of absolute endpoint rotation angles from three-axis return counts | 1.162894, 1.162901 | 1091.111, 1091.118 | 1088.05–1094.37 |
| Same angle test with the commutator removed at identical bookings | 1.140141, 1.140058 | 1069.762, 1069.685 | 1066.43–1073.25 |

The forecast is \(m_pc^2 C_n/C_p\) with zero intercept. Its additional standard uncertainty from the physical anchor is below \(0.00000034\) MeV. Using the measured neutron to adjust an additive offset or charge-dependent coefficient would consume the comparison. The test rejects these two direct proportionalities on the specified material and faces. The published neutron mass lies about 48 MeV and 152 MeV below the respective forecasts. Both candidates can still share a dominant rest-energy contribution invisible to a difference measurement.

The cell excerpt comes from the archived sphere of 1,342,177,280 cells. Direct USB extraction reproduced all selected bytes and gateway addresses. The archive's single-shot product preparation produced 8 and 5 active incident bookings on the two faces. The precision measurements above repeat the archived sequence of addresses and sector tags using fresh uniform triplets in each tagged sector. Uniform marginals also describe the supplied determinant, the erased-port source and the uncorrelated mixed source. For each contact the labs acquire all eight joint signs of three independent SWAP banks. The clipped squared setting equals two on an active booking. Equal-sector material has active probability \(8/27\) and opposite-sector material \(4/9\). Expected total settings on the two faces are \(640/27\) and \(608/27\), giving the exact \(20/19\) ratio for this word. Complementing all cell and peer tags preserves every same/opposite relation, interchanges the one- and two-mark labels, and preserves the full booking distribution. Any ensemble pairing each word with its complement at equal weight therefore gives an exact one-mark/two-mark ratio of 1 for this cost. The proton anchor on that ensemble would give 938.27208943 MeV for both candidates and a zero split, missing the observed 1.29333251(38) MeV. [Original bytes](../archive_cell.json) · [Archive addresses and sweeps](../sphere.py)

The angular-workload test counts each serviced endpoint on the face. A face edge rotates two such endpoints. A contact leaving the face rotates one. At each active setting the labs measure the three coordinate returns of a sharp triplet. The positive diagonal entries of every enrolled \(SO(3)\) turn give \(g=\arccos[(\sum_j\sqrt{p_j}-1)/2]\). The estimated active fractions weight these independently measured turns. Native predictions are 8.17763 and 7.03170 radians per two sweeps. Each detector bank has \(2^{26}\) simulated enrollments. Exact binomial bounds with a union allowance for 20,000 proportions cover all active fractions, return readings and reported meter fractions in both labs with at least 99% joint counting confidence. Monotone bounds go through angles, products and the proton-normalized quotient. [Shared-seam angular derivation](../../sphere_effort/README.md)

## Connected work

Compare the joined object with three fragments that receive the same individual service. Conditional on any public booking history \(h\), the native operator on the three sharp ports is \(U(h)=U_1(h)\otimes U_2(h)\otimes U_3(h)\). Separate service on three copies with matched bookings produces the same operator on their joint colour. Hence the compensated comparison \(U_{\rm fragments}^\dagger U_{\rm face}\) is exactly the identity on this sector for every tape length, including on an entangled input. Forming the joint product at each contact and multiplying the three one-port transcripts separately independently reproduce this equality on the archived history. Coupling identical public bookings makes the net number of extra charged bookings vanish as well. This identifies the connected contribution to these comparison instruments. An unknown common per-word energy offset cancels. [Finite native branch factorization](../ProductBranch.lean) · [Particle-paper fragment threshold on Interval Echo](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex) · [OPH compensated-formation and mass instruments](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

The added reversible separator exchanges a compact address with a three-fragment address. In the powered comparison it supplies the contact Hamiltonian \(-bP_D\) on a compact face, with \(P_D\) the transported determinant projector. It supplies no contact across independent fragments. In meter units the allowed transfer on the determinant channel is
\[
(\mathrm{compact},D,k)\;\longleftrightarrow\;(\mathrm{fragments},D,k-b).
\]
The orthogonal channel keeps \(k\), and an out-of-range battery reading leaves that arm in place. This permutation conserves total material-plus-battery energy at every \(k=0,\ldots,6\). Splitting uses the mechanical separator in every arm, including the baseline arm \(b=0\). Native service supplies the dressing and local histories. The geometry switch, work reservoir and optional three-body attraction are declared apparatus.

| Preparation and contact | Booked work and transfer |
| --- | --- |
| Sphere product or supplied determinant, native service with the separator | Both labs saw zero connected meter changes. Every split retained the same battery reading. Each bank's simultaneous upper bound on a three-quantum change is \(2.27\times10^{-7}\). |
| Supplied determinant on a face, \(b=3\) | Batteries at 0, 1 or 2 could not split the object. Every battery at 3 through 6 split it and lost three quanta. Capturing it into the face with an empty battery returned three quanta. |
| One constituent independently replaced, same powered contact | The resolved three-quantum fraction on full batteries was approximately \(1/9\). At initial level 3 the four readings spanned 0.11110–0.11118, with a simultaneous interval envelope of 0.11091–0.11137. |
| Product on a face, or intact determinant already on three nonadjacent ports | Split at unchanged battery level. The same colour witness survives on the nonadjacent ports. |
| Same intact face, \(b=-3\) | Splitting from an empty battery credited three quanta. |

The battery resolves integer work quanta on this control. Assigning the proton's **whole** rest energy to a **breakup** quantum would require a separate formation measurement referenced to the vacuum and balancing reservoir. Adding \(z_1 I\) to both compact and fragment energies of the one-mark word and independently \(z_2 I\) to the two-mark word leaves every work reading invariant. This is an exact reason why the present breakup meter cannot establish an absolute proton or neutron mass. The comparison does detect an actual three-body term when the apparatus supplies one. [Battery and offset tests](test_mass.py) · [Microphysics discussion of defect energy](../../../../../paper/screen_microphysics_and_observer_synchronization.tex)

## Which symmetry did the colour readers resolve?

For \(D=\sum_{ijk}\epsilon_{ijk}|ijk\rangle/\sqrt6\), a common change of colour frame acts by \(V^{\otimes3}D=(\det V)D\). The vector is invariant under diagonal \(SU(3)\). Its projector is invariant even under common \(U(3)\) and under complex conjugation. In \(\mathbf3^{\otimes3}\), \(\bigwedge^3\mathbf3\) has dimension one. The four-basis correlation assay identifies that trilinear channel when all three detectors know their relative frames. Every material word in this experiment uses the same colour singlet. The centre charge, colour correlation and material mark sum leave unresolved electric charge normalization, \(uud\) versus \(udd\) flavour, baryon number, spin and mass. Establishing a local gauge symmetry also requires a comparison of transported frames and dynamical gauge observables. A common-frame invariance on three receivers tests the diagonal representation. [Finite colour coincidence inequality](../../../mamenas_visser_defect_catalogue/particle_search/ColourReadout.lean) · [Finite gauge and centre classification](../../../../../code/defect_particle_classes/PROOF.md)

The two labs also enroll all nine single-qutrit Weyl frame choices \(X^a Z^b\). All nine common rotations retain the three-quantum work signal on the supplied determinant. For three hidden, independently chosen frames, the \(9^3\)-choice twirl sends the colour to \(I/27\). The two measured intervals for a three-quantum transfer are \([0.03690,0.03714]\) and \([0.03692,0.03716]\), containing \(1/27\). Publicly undoing the independent choices restored every enrolled transfer. This checks what the frame comparison contributes to the singlet measurement and why the same readout supports both putative nucleons. [Symmetry and meter records](results.json)

## Reproduce

From the RER root, run

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.nucleons.mass --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/nucleons/mass
```

Each price, failed transfer and null bank is present in the receipt. Running the module without the check flag regenerates the receipt with the fixed seeds.

