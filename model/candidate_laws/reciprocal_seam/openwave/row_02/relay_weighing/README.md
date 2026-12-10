# What moves in four ordinary contacts, and what can a receiver weigh?

A one-load difference travels four gateways on Level 202 without a transport booking. At the destination the receiver can distinguish the two preparations. Its local charge changes by **+e**, even though the preparation removed **+e/3**. The other participating owners retain a net change of **−4e/3**. The four-handoff signal is therefore a real moving difference in material occupation; identifying its final vacant site as the entire moving charged object would give the wrong sign and magnitude. [Sharp charge records](readings.json) · [Original four handoffs](../../row_30/SHARP_MATERIAL_DISTURBANCE.md)

## Follow the excitation by its records

In the released preparation, observer 1597171854 held one stock and read charge +1 in thirds of e. On a second preparation, remove its stock. Keep the service order, enrolments and other preparations fixed. The two replicas ask where a difference of one load is visible and which charges the named owners compare. The original arm is archived. The vacancy arm applies the registered strict and quiet operations to it. Flux changes are measured against each preparation's seam reference. [Release selection and run manifests](../../../RUNS.md)

| Handoff | Service rank | Observer receiving the one-load difference | Which preparation records strict formation |
|---|---:|---:|---|
| 1 | 8 | 1597171849 | Vacancy |
| 2 | 16 | 1597171851 | Original |
| 3 | 21 | 1597171848 | Vacancy |
| 4 | 22 | 1597172612 | Original |

Only the order of the appointments enters. No speed in observer clock units follows from the ranks. At the fourth appointment the original double sends +3 thirds outward by its own seam convention. The receiving vacancy has the opposite flux and becomes a single with −3 thirds. In the intervention the incoming pair is a single and a vacancy, hence quiet. The receiver stays vacant. This predicts a charge difference of +3 thirds at the final receiver from the sender's record alone. The archived receiver's settled charge and the exact quiet operation agree. The stored shot had already been examined for other purposes. This is a held channel in a retrospective comparison.

Enumerating both strict formations in the intervention gives four possible sharp charge histories after summing the native collar alternatives, each with probability 1/4. Every history gives the same three totals: −1 third in the five-owner route, +3 at its last owner, and −4 along its first four owners. The distribution of that remaining charge among the four owners varies. The calculation conditions on the original archived shot, matches unaffected preparations and uses the independent disjoint birth preparations for the two new strict writes. The result is a contrast between replicas on these five owners. One may balance the initial preparation charge with a separately identified distant reference outside the causal domain. The comparison does not weigh the energy of that reference.

A local check covers every pair of input labels that differ by one load on the current holder, every peer stock and three initial seam fluxes (0, −3 and +3 thirds), **210 comparisons**. A missing load changes holder in exactly two configurations: the original holder is single against a double, or double against a vacancy. Exactly one replica undergoes strict formation in either case. Consequently the prepared extreme loads along this route enable the four advances, while the same missing load on a background of singles stays at its original owner under every ordinary service. Changing the incoming electric flux changes the seam reading but leaves the decision to transport the load difference unchanged. An incoming flux offset supplies no independent evidence for absorbed mechanical momentum. The [finite material-route proof](../../row_30/MaterialRoutes.lean) also shows that a changed one-load support requires distinguishable guard records, eliminating the corresponding cross term for a reader that leaves those records unread.

## A held velocity measurement distinguishes guide inertia from relativistic rest mass

A separate earlier Collider experiment has both measurements that this route lacks: the translation phase of a prepared excitation and its kinetic frequency and current on one identified 18-port ring. The guide is a commissioned exchange apparatus at Level 202 fixture 4293383343. It predates the current field-carrying release. We reanalysed its archived detector counts on positive modes 3, 5 and 6 on the original clock, translation and current calibrations. Mode 6 supplies no energy or speed to the fit. The original joint 99% simulated-pointer bounds cover all the settings. [Pointer counts and all calibrations](../collider_dispersion/README.md) · [Held-current calculation](guide.json)

In guide units the clock intervals are [0.49310, 0.50803] and [1.16683, 1.18177] at p₃ = π/3 and p₅ = 5π/9 (bounds here rounded out). For a cosine band, K(p) = offset + A(1 − cos p). Subtract the two clocks to find A independently of their common energy zero. The inverse curvature 1/A at rest lies in **[0.97820, 1.02254] guide mass units**. The prediction A sin p₆ lies in **[0.84693, 0.88533]**. The held independent current at p₆ = 2π/3 gives **[0.79600, 0.92272]** in the same speed units.

For any positive-energy relativistic shell with R ≥ 0 and c > 0, K(p) = √(R² + c²p²) − R has nondecreasing derivative on p > 0. Its velocity at p₆ must be at least the secant from p₃ to p₅, hence **at least 0.94366** on the same readings. This exceeds the held upper bound. The argument also covers R = 0. A common additive energy offset cancels. Higher clock windings cannot restore a positive shell on this instrument: on such a shell K ≤ p v, and the measured p times the upper current bound is below the short clock cut on each setting. The result uses the guide identification of measured signed current with packet velocity. This rules out that relativistic interpretation of this guide across these modes. The low-momentum guide inertia remains measurable within its specified band.

## Matter and rest mass on the tested domains

For these experiments, material identity is a reproducible set of readings. An owner can identify a settled charged excitation by its retained charge and correlated partner. On ordinary contacts that particular single stays with its owner. A different material observable, the missing load, advances freely of bookings along the four contacts but leaves a spatially extended charge difference. On the guide, two clocks predict the held transport current of the same commissioned mode, giving a scoped kinetic inertia. A pair's static electric energy can also be isolated with a material echo once the field reference and action unit have been specified. [Selected charged excitation](../selected_state/README.md) · [Material echo](../../row_30/cap_reading/README.md)

To weigh relativistic rest mass by motion, observers need independent momenta and kinetic increments of the **same excitation**, measured with the same clock, ruler and energy reference. If such a branch satisfies the positive mass shell, a single nonzero increment K gives R = (c²p² − K²)/(2K). Further momenta, velocities or an independent rest-energy measurement test the identification and distinguish it from a different band. A single fitted shell cannot serve as an independent test of itself. For the specified electric-release comparison, signed loads and static-link work supply none of those independent kinetic increments. An absolute sector-energy offset consequently remains unidentifiable from these reads. An extended excitation including the residual charge, a different invariant, or another law-selected moving branch needs its own tagged momentum and energy comparison. Row 02 stays Open and row 30 stays Partial. [Finite implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) · [Exact offset ambiguity](../native_mass_identifiability/README.md)

## Reproduce

From the research repository root, run the following. The first command also checks the twelve owner records against the mounted run after verifying its manifest. Omitting the final two arguments replays the bundled projection.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.relay_weighing
a='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
.venv/bin/python -B -m "$m.measure" --check --run "$a"
.venv/bin/python -B -m "$m.guide" --check
~~~
