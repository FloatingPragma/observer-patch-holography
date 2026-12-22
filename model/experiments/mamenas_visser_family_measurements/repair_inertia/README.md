# From a booked repair to an independently measured inertia

At the same squared-mismatch booking $\Phi=1.442608$, a small momentum kick gave the first triplet effective masses **3.404 and 3.392** and the second **0.30285 and 0.30282** in the two laboratories. Units are $\hbar$ times one accepted clock tick per squared lattice spacing. These readings come from the motion of localized packets released onto the supplied two-rail route. The seam setting was fixed by earlier SWAP counts. The position detector never reads the stock, internal phase or generator. [Position and clock readings](results.json) · [All position histograms, gzip](positions.json.gz)

![Seam angular advances and measured changes in packet speed as the repair contrast increases. Both triplets track their separate predicted curves.](response.png)

## Which repair quantity counts as energy?

Three quantities can be measured separately. A booking records the contrast $\Phi$ before service. Repeating SWAP on fresh outgoing stocks measures how much contrast was removed. Interfering a material mode with a specified reference measures phase per unit time. The Mamenas–Visser common endpoint rotation makes their relation particularly simple. Put $B=\rho_a-\rho_b$ and let $\mathcal P(B)=\sum_k P_kBP_k$. Orthogonal sector projection and unitary invariance of the Hilbert–Schmidt norm give the exact identity

$$
\Phi_{\rm before}-\Phi_{\rm after}=\|B-\mathcal P(B)\|_{\rm HS}^2 .
$$

Two orthogonal preparations within one sector retain all their mismatch at every common service, including a nonzero turn. Both independent 99% measurement intervals for the mismatch removed include zero. Two opposite cross-sector phase preparations at the same nominal $\Phi=2$ lose all their mismatch at the first service. Both interval lower bounds exceed 1.9943. This contrasts energy inferred from a maintained **relative phase rate** with energy assigned to each unit of mismatch erased. The microphysics paper also exhibits a seam-weighted *mean* kinetic energy measured with a phase grating, and uses a transverse material clock to distinguish its underlying spectral lines. The spacetime paper gives other probes with rest gaps 48 and 192 and equal kinetic mass. [Pre- and post-service SWAP records](results.json) · [Microphysics and observer synchronization](../../../../paper/screen_microphysics_and_observer_synchronization.tex) · [Mass and exterior clock records](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## Finite implication on the moving material

At $Q_p=0$ and fixed repeated seam the two hands have different measured angular gaps. Let $b$ be the sector, $h$ the distance of one chart translation and $\tau$ one accepted tick. The prior three-axis experiment finds $g_b=\theta\sqrt{A_b\Phi+B_b\Phi^2}$ with $B_b=A_b/4$ on the internal seams. The angular frequency of the circular mode against the stationary axial mode in the **same** triplet is $g_b/\tau$. The reference energy difference is therefore $\hbar g_b/\tau$. Assigning this difference as a defect’s formation energy above its host requires a host or work reference for that defect. A scalar phase common to one committed sector cancels on its ordinary branch. [Stock and three-axis counts](../sphere_effort/seam_spectrum.json) · [Finite invariance of recorded branch phases](../../../candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean)

On the cubic two-rail route the transverse-uniform, positive-spin axial waves form an invariant section. For dimensionless momentum $q=ph/\hbar$, the two-tick map on the section is $C\exp(-2iqX)C$, with $C=\exp(-ig_b Z)$. Its half trace is $\cos(2g_b)\cos(2q)$. In the positive principal band $0<g_b<\pi/2$ this gives

$$
\omega(q)\tau=\tfrac12\arccos\!\left[\cos(2g_b)\cos(2q)\right],\qquad
m_{\rm kin}=\left.\left(\frac{d^2(\hbar\omega)}{dp^2}\right)^{-1}\right|_{p=0}
=\frac{\hbar\tau}{2h^2}\tan(2g_b).
$$

The formula applies away from the flat-band point $g_b=\pi/4$. For weak bookings $m_{\rm kin}\simeq\hbar\tau g_b/h^2$ and the zero-booking limiting speed is $h/\tau$. Here the small-gap rest energy and mechanical inertia share the same leading phase scale. At larger bookings curvature and rest frequency differ. A negative curvature at the chosen band maximum means the packet moves opposite the applied momentum. It is compatible with a positive rest frequency. A smooth massive curvature does not exist at the zero-booking cusp. [Two-rail route](../../mamenas_visser/defect_field.py) · [Clocked dispersion measurements at other mesh and time units](../charged_leptons/README.md)

## Independent test with momentum kicks

Each lab enrolled packets with thirteen neighboring momentum components centered on a kick of eight positive or eight negative integer windings. The source filters the positive band. More than 99.86% of launches were registered within one eighth of the ring from the centre. Two independent position banks record launch and arrival at tick 240. Timing uses material Interval Echo event bits, with one Mamenas–Visser service per accepted tick. On rings of 2,048 and 4,096 sites the detector compares the angular centres of the two position histograms. The speed is their signed shift divided by the measured flight time. Near zero momentum, $m_{\rm kick}=\Delta p/\Delta v$ compares opposite launches. The source wavelength and translation gates set the momentum ruler. The independent calibration of those gates is explicit in the [charged-family winding experiment](../charged_leptons/README.md).

The pre-release stock value, fixed generator and finite packet aperture predict each arrival without using its positions. The finite prediction for a packet sums the phases of adjacent Fourier components at the two times. This includes its width and finite momentum and tends to the curvature formula as the kick and width shrink. Every one of the 44 reader/mesh/arm comparisons contains its finite-aperture forecast at simultaneous 99% counting coverage. Each raw bank is a seeded multinomial draw with $2^{34}$ enrollments. These are simulated source–receiver trials. The large-sphere archive supplies the separate formation and workload evidence.

| Booked $\Phi$ | Sector and route | Zero-momentum prediction | Two observed finite-kick masses on 4,096 sites |
| ---: | --- | ---: | --- |
| 0.15997 | First, routed | 0.22010 | 0.22053, 0.22049 |
| 0.64171 | First, routed | 0.60151 | 0.60174, 0.60173 |
| 1.44261 | First, routed | 3.38966 | 3.40361 [3.1426, 3.7120], 3.39155 [3.1323, 3.6976] |
| 1.44261 | Second, routed | 0.30248 | 0.30285 [0.3006, 0.3051], 0.30282 [0.3006, 0.3051] |
| 1.90123 | First, routed | −3.77000 | −3.77205, −3.76328 |
| 1.90123 | First, commutator removed | +2.93035 | +2.93610, +2.92741 |
| 1.44261 | First, on-site only | No momentum response | Both curvature intervals include zero |
| 0 | Zero-turn routed guide | Gapless cusp | Both packet directions travel one site per tick, within counting error |

The contrast booking alone cannot assign one mass to all sectors or isolate an electron. The positive relation established here is from **addressed repair phase per tick** to **measured inertia on the specified route**. Fixing a physical mass with one line defines a unit. A distinct branch or held-out mass ratio on the same clock tests whether the unit transfers. [Lepton calibration and held-out tests](../charged_leptons/mass/README.md)

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.repair_inertia --check
~~~

