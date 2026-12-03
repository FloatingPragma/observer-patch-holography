# Which recorded excitations best resemble the Standard Model bosons?

The closest leads are a local electromagnetic response, a neutral colour disturbance that reaches another observer, opposite signed weak flips, a neutral weak response and a scalar pair comparison. None yet has a measured physical spin or pole mass. A prepared port instrument can resolve the empirical W/Z ratio when deliberately calibrated to do so. Two independently specified native-port normalizations give different ratios. [Replay](boson_candidates.py) · [Source settings, detector counts and six candidate assignments](boson_candidates.json)

| Target | Best current preparation and observed property | Discriminator |
| --- | --- | --- |
| Photon | The native booked electromagnetic port pulse is a local lead. An electric turn on a moving weak stock gives a received signal and can reach unit long-wave slope on a prepared circuit. | The mobile sideband changes speed when its incoming stock momentum changes and disappears on the empty-carrier control. Identify a vacuum-supported electromagnetic signal with two transverse polarizations and independent receiver timing. |
| Gluon | On a colour-aligned background a local colour turn produces a signal at the opposite birth mouth with zero excess electric charge. Four independent directions were resolved per fixed background, eight across four labelled preparations. | Seek adjoint dynamics on one common physical reference. Test the relevant transverse or jet observable in the chosen phase. |
| W⁻ | On an upper-filled reference a local weak turn creates a lower reading that crosses the seam. The receiver registers excess charge −1 relative to the control. A coherent vacancy/upper pair separately gives transverse weak stiffness. | Determine whether the mediator of a charged-current transition has a vector resonance. The present moving tag is a weak stock flip. |
| W⁺ | On a lower-filled reference the conjugate weak turn reaches the receiver as an upper reading with excess charge +1. Its transfer probability matches the W⁻-like preparation. | Measure the charge-conjugate vector resonance in the same energy and momentum convention. |
| Z | A coherent upper shared with a vacancy gives a responsive neutral weak–hypercharge direction while the electromagnetic direction is silent on that preparation. | Follow an independently calibrated neutral excitation or reconstruct a neutral-current pole. The local curvature is sensitive to the supplied central gain. |
| Higgs | A sealed observer can distinguish the symmetric sharp-load score of a formed pair. Relative weak rotations explain its singlet pointer. A separate marked-bond instrument gives a mobile transition at 0.61803 exchange units. | The uniform radial pulse has zero inelastic response on the tested compact modes. A spin-zero radial resonance at fixed gauge orientation, and a change of other measured gaps on the same vacuum, would distinguish a Higgs. |

Electromagnetic first arrivals, charge-neutral colour rotations and weak rotations refer to different source comparisons. The internal axes of those pulses supply no measured Lorentz spin or helicity. The W signs above are the electrical signatures of two independently prepared background changes. [Native photon search and light-like material sidebands](../../observer_tests/photon/CARRIER_SIDEBANDS.md) · [Scalar, colour and weak controls](../../observer_tests/scalar/ELECTROWEAK_STIFFNESS.md) · [Native Higgs lead](../../observer_tests/scalar/HIGGS_SEARCH.md)

## Does a single W anchor predict the Z?

Use the twelve port generators actually specified by the common service. On the weak block these are $H_p=-(I+n_p\cdot\sigma)/2$. The axes satisfy $\sum_p n_p=0$ and $\sum_p n_p n_p^T=4I$. We prescribed equal Euclidean norms for the coefficients of four port words. The central word has coefficient $1/12$ at each port. The three weak words have coefficients $-\sqrt3\,n_{pa}/12$. These give a definite control convention. Actual finite pulses were implemented as forward and reverse sweeps of individual port rotations. Doubling the Trotter subdivision from 8 to 16 changed every tested matrix entry by less than $10^{-6}$. [Native-frame generator](../../../../experiments/joined_seam/current_epoch.py)

An independent Ramsey comparison of all twelve ports used X- and Y-oriented single stocks and withheld the Z axis. It measured the weak gain $g=0.577447$ and central gain $g'=1.000048$ in common pulse units. These are drive gains. The positive-phase upper/vacancy pair then supplied independent odd-exchange counts on both charged axes and the neutral direction. The weak tree-mass interpretation maps its W magnitude to 80.3625 GeV. All neutral target values below are compared against 91.1879 GeV. [2026 PDG gauge and Higgs boson summary](https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf) · [Conditional finite weak mass theorem](../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

| Central word gain relative to equal norm | W-anchored Z from independent gain calibration | Z from held-out odd counts, in W-anchored GeV |
| --- | ---: | ---: |
| 1, equal port-word norms | 160.711 | 160.386 [159.560, 161.217] |
| 0.5, half central gain | 106.304 | 106.245 [105.583, 106.911] |
| 0.309639, fitted to the external W/Z ratio | 91.1879 by construction | 91.186 [90.571, 91.806] |

The first two source schedules set their gains before opening the Z target. They both miss it under the stiffness-to-mass hypothesis. The third is a positive detection control. It sets $g'/g=\sqrt{(m_Z/m_W)^2-1}$ from both external masses, and independent detector draws recover the fit. All three preserve the two charged channels and their charge signs because changing the central word leaves the transverse W words identical. The direct electromagnetic-axis control recorded zero odd outcomes on each of the three gain arms. In all ten charge-transfer panels the newly booked receiving observer saw 35,900–36,345 lower arrivals for the negative branch and 35,903–36,443 upper arrivals for the positive branch per 33,554,432 replicas, versus zero at idle. The quoted Z intervals propagate independent binomial intervals on pooled weak and neutral counts and the PDG one-standard-deviation W input. They describe the simulation with the stated mass interpretation. Physical pole and gauge kinetic matching remain additional measurements.

## The three gauge-paper calibrations

A different hypothesis uses the gauge paper's plaquette trace and renormalized couplings. For comparison, inserting each named input into the tree relation gives the following W-anchored values. [Bare plaquette, running-scale premises and matter-content alternative](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1091)

| Gauge-paper input | $\sin^2\theta_W$ | Tree conversion $m_W/\sqrt{1-\sin^2\theta_W}$ |
| --- | ---: | ---: |
| Bare five-dimensional plaquette trace, at the cell | 3/8 | 101.651 GeV |
| Declared running chain, evaluated at $m_Z$ | 0.23074 | 91.626 GeV |
| Three copies of $16+\overline{16}$ and one complex Higgs doublet on that chain | 0.2056 | 90.164 GeV |

The first value belongs to the bare cell action. The second uses the paper's declared slope and scale choices. The third changes the matter running. The two low-energy values use a renormalized coupling at a scale already labelled $m_Z$, and the on-shell mass ratio includes pole matching. Their numerical proximity identifies choices worth testing. None is a blind recovery of the Z pole from this collider's W anchor. Coherent path weights and these gauge kinetic couplings are distinct quantities. [Pole-scale and self-energy counterfamily](../../../../../Lean/Screen/ElectroweakPoleScaleQuotient.lean)

## Can the same receiving observer distinguish an electric pulse from a scalar pulse?

We reconstructed one line from two simulated quadrature counts at each of 256 exposure settings. Each setting used 33,554,432 fresh replicas. For the electric arm an interference selector compared opposite local electric quarter-turns, giving half their signed amplitude difference. The marked-link arm exchanged the addressed internal port with its birth gateway. The radial arm applied a uniform exchange on all home links. Every arm used the **same named receiver on the opposite birth cell**, the same local weak-down reference and the same exposure clock. The radial arm changes the compact eigenmode's phase; its measured support at that remote port is exactly zero. The 0.61803 line was fixed in advance from the previous exchange experiment.

We set a threshold at half of the marked-link amplitude on the rank-8 Level 13 training birth, 0.05221. The rank-10 birth and four Level 202 birth comparators were held out for this comparison. Every first compact mode gave a marked-link amplitude above threshold (0.09177–0.10443), an electric-odd amplitude below it (0.03224–0.04492) and a radial amplitude below 0.00005. All four complementary slice polarizations initially gave quiet readouts for every arm. Choosing a second link from the *local source port amplitudes alone*, before consulting any remote outcomes, recovered the marked line at 0.07946–0.07949 and the electric line at 0.02791–0.02796 on every complementary polarization. A simultaneous 95% sampling radius for the 50 complex amplitudes at this prespecified line is 0.000077. The outcome isolates a dark contact in the first measurements. The uniform radial null survives the polarity and contact checks since the initial mode is an eigenvector of the symmetric internal exchange.

The mobile electric and marked-exchange arms can share a spectral frequency and still be distinguished by the receiver's response to independent source settings. Both require a prepared material mode. These experiments run on commissioned replicas of two Level 13 and four Level 202 birth geometries. [Per-source records, alternate ports and all 256 quadratures](boson_candidates.json)

From the RER root, with its sibling LDC fixtures available, run

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.boson_candidates
```
