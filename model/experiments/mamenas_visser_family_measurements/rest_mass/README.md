# Rest mass from a kick on a recorded excitation

Two simulated observers independently weighed circular excitations selected on four returned ports of **level 13, cell 0**. Each observer split a selected excitation into a resting path and a path with measured momentum, read their frequency difference on a shared clock, and separately measured the resting line against the axial mode in the same material. At the finest setting every recoil interval, at both tested momenta, contains the independently measured resting line. One physical anchor gives the following results. [Full enrollments, clock tapes and source–receiver counts](results.json) · [Original cell bytes and remote ports](../nucleons/archive_cell.json)

| Returned port | Booked turns per source word | Standing energy A / B | Mass from recoil A / B | Calibrated mass A / B, MeV/$c^2$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 5 | 0.76982 / 0.76979 | 0.77033 / 0.76979 | 0.510999 / 0.510999, anchor |
| 2 | 3 | 0.45645 / 0.45648 | 0.45645 / 0.45649 | **0.30278 / 0.30303** |
| 4 | 2 | 0.32006 / 0.32004 | 0.32010 / 0.32000 | **0.21234 / 0.21242** |
| 10 | 2 | 0.47531 / 0.47526 | 0.47523 / 0.47528 | **0.31524 / 0.31550** |

The standing and recoil columns use chart units with $\hbar=c=1$. The table uses the first of two registered kicks, at winding 2. Port 1 at mesh 64 and winding 2 takes the electron mass of 0.51099895069 MeV/$c^2$ as the unit convention. Each lab uses this single scale for every other port, winding and mesh. The three held calibrated intervals in lab A are [0.30180, 0.30377], [0.21167, 0.21302] and [0.31421, 0.31628] MeV/$c^2$, rounded outwards. The intervals cover counting uncertainty conditional on the registered instrument and published booking. The anchor's physical uncertainty is $1.6\times10^{-10}$ MeV/$c^2$. The port numbers identify repeatable material preparations. Charge, spin and species identification require their own assignments. [CODATA electron mass](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf) · [Particle assignment studies](../assignments/README.md)

## What an observer needs to measure

1. Read a tagged excitation at rest and a fresh copy after a known momentum kick $p$. A one-site translation interferometer measures the spatial wavelength. An independently timed, zero-turn pulse measures the limiting speed $c$ on the same rods and clock.
2. Interfere the two momentum paths. Their phase change per unit time gives the recoil **energy increment** $T=\hbar(\omega_p-\omega_0)$. On a common relativistic mass shell, $(E_0+T)^2=E_0^2+c^2p^2$. One nonzero increment then fixes
   $$m=\frac{E_0}{c^2}=\frac{p^2}{2T}-\frac{T}{2c^2}.$$
   An unrecorded phase common to this excitation cancels between the two paths. The zero-gap control has $T=c|p|$.
3. Hold out a second momentum and the direct rest experiment. In the latter, the selected circular mode interferes with the stationary axial host in the **same returned sector**. The signed phase gives $E_0=\hbar\omega_0$. Agreement tests the common dispersion and host on this apparatus. A change of the whole material sector's energy relative to a different sector would require a reference capable of comparing those loads.

The implication in step 2 is already machine-checked in OPH. A standing spectral line, macroscopic gravitational pull, particle name and absolute SI clock calibration need not all be measured to determine a **ratio** of rest masses. A single independent energy or time standard attaches units. [OPH mass-shell and reference theorems](../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) · [Rest energy, inertia and active mass](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## Which material the observers weigh

The first three port addresses with returned sector 1 are 1, 2 and 4. Taking every other address in the same sector with the workload of port 4 adds port 10. The selection uses the archived sector labels and active bookings alone. Port 7 supplies the zero-turn record. At each occupied port, the experiment reconstructs the delivered stock from its original aligned launch and the genuine two-sweep internal and gateway bookings. Preparing many copies, it measures the stationary axial and two circular outcomes of that port's repeated service. At the original strength, the enrolled positive-circular fractions are 0.3874, 0.2849, 0.4595 and 0.3421. Both readers retain the other outcome counts. [Original extraction and ordering](../nucleons/sphere.py) · [Source selection and meters](__main__.py)

The experiment repeats each published service word. The original formation archive contains sector, comparison and polarization cuts. The new interferometry is a conditional replay. For the moving test the apparatus supplies coherent translations and the momentum-path splitter and recombiner. It enrolls a circular eigenmode and maps it coherently into each path's positive band. The matched axial reference is the specified material vacuum for this measurement. Each interferometer count is conditional on that enrollment. The source survey and repeated-enrollment records include its success and refusal rates. Accepted Interval Echo handoffs drive the Mamenas–Visser word and the route. Local phase evolution alone gives zero transported speed on the parked control.

## Finite ruler and smooth limit

Write $h$ for one site, $\tau$ for one accepted tick, $q=ph/\hbar$, and $g$ for the positive circular phase per word against the stationary host. Applying the ordered turns in their original sector yields the rest coin $C$ in the circular basis. The axial section of the supplied two-rail guide has two-tick operation $C\exp(-2iqX)C$. On the principal branch $0\leq g<\pi/2$ its half trace obeys $\cos(2E\tau/\hbar)=\cos(2g)\cos(2q)$. A read of $d=T\tau/\hbar$ therefore determines $2g$ as the angle of the point with coordinates $(\sin 2d,\,\cos 2d-\cos 2q)$. For $0<q<\pi/2$ the recoil decreases continuously from $q$ to $-q$ as $g$ traverses this branch. The finite ruler inverts this relation without using the standing line. A one-cycle read resolves its phase branch. The pulse arrives one site per accepted tick, so $c=h/\tau$. [Finite recoil identity](RestReadout.lean) · [Two-rail translation and position detector](../repair_inertia/README.md)

At mesh 1 the original recorded fired services use $s=\sqrt2$. The independent standing energies at ports 4 and 10 are **0.3648 and 0.5692** per word despite identical counts and squared-contrast budgets. At port 1 a small kick actually **lowers** the energy. Its resting line measures a positive gap above the stated axial host, while its low-momentum kinetic curvature is negative. A positive relativistic mass fit with the unmodified smooth formula fails on that coarse drive.

The controlled refinements use $h=\tau=1/N$ at $N=16,32,64$ and the same active addresses. Fresh SWAP comparison stocks publish a common contrast near $\sqrt2/N$ at every fired service. The actual matrices, directions and ordering enter separately at every port. This is a weaker service on a finer supplied guide. The original level-13 sphere and its logged bookings are kept as a separate measured case.

There is an explicit limiting mass. For a sharp sector with coordinate vectors $v^{(b)}$, the first-order rotation in one weak word is $-\theta\sqrt2\sum_{\mathrm{fired}\ (i,j)}\widehat{v_i^{(b)}+v_j^{(b)}}/(4N)$. The commutators and ordering corrections per word are $O(N^{-2})$. Hence at the ideal common contrast, or with $Ns_N\to\sqrt2$, the resting angular frequency tends to
$$\mu_b=\frac{\theta\sqrt2}{4}\left\|\sum_{\mathrm{fired}\ (i,j)}(v_i^{(b)}+v_j^{(b)})\right\|.$$
Expanding the independently derived two-tick identity at $q=p/N$ gives $\omega^2\to\mu_b^2+p^2$ on the tested axial guide, in these units. The limiting masses in address order are **0.77226, 0.45650, 0.32279 and 0.47560**. At the finest measured setting the standing frequencies differ from these ideal limits by up to **0.86%**. The finite measurements resolve this difference separately from their counting error. This gives a specific link to maintenance effort on this construction. Observers need the orientations of the booked repairs as well as their number.

The two reader streams are independent seeded simulated measurements. Each signed phase component uses $2^{29}$ draws, aggregated as binomial counts. A union bound gives 99% simultaneous counting coverage for the signed phase means across the experiment. The nonlinear phase, recoil and conversion intervals propagate those bounds. The blank site's finest intervals include zero and have upper bounds below $0.00016$ in chart units. A subsequent test put two native SWAP clocks on these four selected polarizations and on each one's axial host. Calibrating a clock at port 1 failed to predict the other three mass ratios with either probe material. At an opposite-sector neighbor the two-mark radar has identical expected readings on both preparations. An independent proper-volume or universal lapse response on the same excitation would supply a new gravitational comparison. [Same-source clock and radar counts](../assignments/gravity_mass/same_source.json) [Volume and exterior-clock test](../assignments/gravity_mass/README.md)

From the RER root, replay the meters and check the record identities.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.rest_mass --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/rest_mass
~~~

From the RER Lean directory, check the finite recoil implication with `lake env lean -j1 ../model/experiments/mamenas_visser_family_measurements/rest_mass/RestReadout.lean`.

