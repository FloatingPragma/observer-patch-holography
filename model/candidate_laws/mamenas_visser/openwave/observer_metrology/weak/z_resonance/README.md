# Can a neutral receiver identify the Z?

Two simulated stations compared a candidate resonance using a receiver that could detect an interaction while leaving the matter charge unchanged. On the supplied weak interaction the charged left- and right-handed sources gave different production rates at the heavier pole. An ordinary neutral oscillator with the same frequency and the same average rate gave equal left and right readings. The two native source assignments tested on the sphere each yielded a different, separately explained signal. The Z⁰ remains a candidate. [Measured spectra and asymmetries](results.json) · [Compensated sector comparison](sector_results.json) · [Finite identities](NeutralResonance.lean)

## What distinguishes the heavier pole

The earlier independent clock placed the Z-like standing frequency in **[0.497944, 0.498133] radians per weak chart tick** (endpoints rounded outwards). At that frequency the blind neutral receiver admitted the following charged-source asymmetries, $A=(N_L-N_R)/(N_L+N_R)$, from independent equal exposures. All failed emissions, delay-clock refusals, missed absorptions and opposite-charge outcomes are counted in the denominator for each source's rate. [Prior clock and independent current readings](../README.md) · [Original joint counts](counts.json.gz)

| Prepared interaction at the same frequency | Laboratory A | Laboratory B |
| --- | ---: | ---: |
| Common weak-current weighting | +0.19213 | +0.19240 |
| Same frequency and average charged yield, equal L/R couplings | +0.00021 | −0.00011 |
| Interchanged L/R weak couplings | −0.19251 | −0.19203 |
| Photon alone, on neutral matter | Zero absorptions | Zero absorptions |

The weak experiment's earlier, independent charged-production measurements predict intervals [0.18472, 0.20080] and [0.18401, 0.20009] in the two stations. The new weak readings lie within those predictions, and both ordinary-oscillator intervals include zero. Each source/receiver setting offered $2^{34}$ simulated launches. The field source, finite-time matter vertex, coherent 64-delay clock, absorption and assignments of physical probe labels are specified equipment. On the declared neutral-current construction a common neutral absorption factor cancels in $A$; independent charged production therefore fixes this detector comparison. [Acquisition and finite absorber](instrument.py) · [Electroweak neutral-current theorem](../../../../../../../Lean/Screen/NeutralCurrentDictionary.lean)

For comparison, the SLD experiment measured the electron left–right Z-pole cross-section asymmetry **0.15056 ± 0.00239** in polarized electron–positron collisions. The model's selected finite-pulse sources and normalized neutral absorber have their own response. A quantitative comparison requires a common physical polarization, production observable and radiative convention. [SLD Collaboration measurement](https://doi.org/10.1103/PhysRevLett.84.5945)

## Native clock search and blind neighbour

Both laboratories measured one-word spin frequencies on **1,920** enrolled addresses across 160 level-12 and level-13 sphere cells. On the declared equipment conversion of one archived two-sweep word per weak-chart tick, every fundamental interval missed the independent Z window, including each laboratory’s interval for the closest candidate on each level. At level 12 the chosen port-0 clock gave 0.499163 and 0.499198. At level 13 it gave 0.499160 and 0.499168. The scan tests these particular fundamental frequencies, clock conversion and 160 cells. [Source population and selection](../../../../../../experiments/mamenas_visser_family_measurements/family_hypotheses/sphere_replication/PROTOCOL.md) · [Measured directional clocks and held addresses](results.json)

A neighbouring port nevertheless resolved a positive cosine component at the Z reference setting, about **0.00638** at level 12 and **0.00893** at level 13. A finite detector bandwidth admits a nearby line. On every estimable setting, the independently forced last-booking responses predicted the blind click fractions within the simultaneous intervals. With a real receiver the integrated asymmetry of conjugate circular sources was compatible with zero with **|A| < 0.00113** in both stations. Reversing the receiver's own circular orientation reversed an apparent asymmetry around **±0.389**. Making its final booking independent of the source removed the resolved oscillatory signal. [Frozen protocol](PROTOCOL.md) · [Booking and click records](counts.json.gz)

The registered turns in either sharp sector are real. Conjugating the source preserves its squared overlap with a real comparison host after any repeated word. At each clock stop, both the public booking probabilities and the conditional dark yields are consequently equal for the two signs. This proves zero ideal asymmetry for that encoding while allowing a measured time-dependent signal. It identifies the information the native detector actually reads; identifying spacetime chirality on these modes requires an independent physical calibration. [Finite conjugation and response proof](NeutralResonance.lean) · [Registered endpoint service](../../../../SPEC.md)

## A second native source with one conserved mark

The stations also compared two sources with a separate spectator outside the collision. Each source has one material sector-1 mark in total. Source L places the mark on the spectator. Source R places it on the colliding port. The stations measured the terminal departure from a randomly oriented coordinate ray in either receiving sector, using independently clamped turns to calibrate each coordinate's efficiency. They retained all **3,298,534,883,328** simulated launches in the source/terminal comparisons. All four level/station combinations recorded zero incorrect committed sector labels. [Frozen sector control](SECTOR_PROTOCOL.md) · [Source, booking and terminal counts](sector_counts.json.gz)

The blind corrected asymmetry was approximately **−0.2000** with sector-0 receivers and **+0.2000** with sector-1 receivers at both levels. Pooling the two receiver materials gave **|A| < 0.00125**. All corrected Z-frequency cosine intervals included zero. The sum of the three squared source overlaps is one in the matching triplet and zero in the other. The isotropic negative-SWAP probabilities are exactly $1/3$ and $1/2$ respectively, giving $A=\mp1/5$ at every delay. The same total sector mark can therefore produce a stable left/right count difference without a propagating Z. [Blind and public reductions](sector_results.json) · [Full reconstruction](sector.py) · [Conserved charge classification](../../conserved_charge/README.md)

The primary clock, native detector and weak-field comparisons have joint 99% counting coverage for their new banks under the specified equipment. The independently seeded sector extension has its own simultaneous 99% intervals. Earlier clock and weak-current calibrations retain their original uncertainty. A native Z identification would require a mass-resolved mode coupled to identified charge-preserving matter on the same construction, with a source-handedness dependence consistent with the physical weak current. These experiments establish the measured response and exclude the two proposed native handedness mechanisms in their declared domains.

## Reproduction

From the RER root:

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.weak.z_resonance --check
.venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak/z_resonance
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak/z_resonance/NeutralResonance.lean)
~~~

Passing the sphere run directory to the first command with --archive also checks the 160 enrolled source excerpts against the original two-sweep bookings.
