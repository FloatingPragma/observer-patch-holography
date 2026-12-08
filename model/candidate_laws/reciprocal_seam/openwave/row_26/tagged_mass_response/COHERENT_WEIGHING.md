# Weighing the coherent Level 202 birth

The charged stock starts at 1597149962. Its neutral partner can occupy four places, the parked home 1597149967 and its neighbours ending in 9964, 9965 and 9966. A neutral move changes neither the three balancing stocks nor the electric record. All four alternatives share the same birth herald. Copies can therefore enter a coherent exchange without anyone first recording the neutral position. Recording that position supplies a dephased control. The quantity measured here is the **complete material energy of the five-stock preparation**, in the registered contact units. [Sharp-source calibration](README.md)

## What charge receivers can weigh

Write \(0\) for the parked home, \(b\) for the birthplace 1597149965, and \(j\) for any of the three neighbours. On the four opening words, the full material generator has diagonal entries 86 except at \(b\), where it gives 53. Its three off-diagonal entries joining 0 to a neighbour are \(-1/2\). These entries come from a neutral exchange with no electric increment. For any density matrix \(\rho\) on this preparation space, the mean energy is

\[
E=86-33p_b-\sum_j\operatorname{Re}\rho_{0j},\qquad p_j=\rho_{jj}.
\]

The compression suffices for this initial expectation. During release the calculation retains exchanges into the surrounding camera, including those that move a balancing stock. The two side receivers \(A=1597149963\) and \(B=1597150009\) count the original lower charge. Define \(R\) as the short-action limit of \((P_A-P_B)/(P_A+P_B)^2\). Their signal gives \(R=R_0+(187/8)p_b\) even for a coherent source. Omitting the last term of the energy equation can cost up to \(\sqrt3/2\) contact units. On the parked and 9964 words, the equal-amplitude even and odd superpositions have energies 85.5 and 86.5. All three charge receivers have identical arrival coefficients on this pair through fourth order at the original switch setting. This comparison concerns those coefficients. [Exact receiver and energy matrices](coherent.json)

The birthplace supplies a third count \(P_C\). Compare \(Z=\lim(P_C-P_A)/(P_A+P_B)^2\). At each of three switch settings, place a different neutral neighbour \(j\) at \(b\) while leaving the parked word fixed. Exchanging two leaves takes three full neutral swaps through home 0. Park the other bonds during these routing pulses. A neutral-vacancy contact at action \(\pi\) implements its swap exactly, including its load phase \(e^{-8\pi i}=1\); a vacant pair stays fixed. Then release all material contacts. These are measurements on identically prepared copies. We infer the energy **before routing**.

All three arrival effects have quadratic coefficient \(I/4\) and vanishing cubic coefficient. The exact quartic effects are polynomials of degree at most two in the common electric energy gain \(g\), since every arrival requires at least one hop. For each route, \(R_j-R_0=(187/8)p_j\). With \(p_0=1-\sum_jp_j\), the three birthplace contrasts give

\[
\sum_j Z_j-3z_0p_0-(z_b+2z_s)(1-p_0)
     =2\eta\sum_j\operatorname{Re}\rho_{0j},\qquad \eta=(g+33)/24.
\]

Here \(z_0,z_b,z_s\) are the diagonal \(Z\) readings of the parked, birth and side standards. A sharp parked reference gives \(R_0=-95/16+17g/24\), so its reading also calibrates a common unknown \(g\). The formula works at every nonnegative gain. At \(g=-33\) this coherence signal vanishes. The exact operator identity covers mixed preparations and complex amplitudes. Dropping any one of the three addressed leaves admits an opposite-parity pair with all retained coefficients equal and energies one unit apart. This necessity applies to this menu of routed short-action measurements. A held complex source gives \(309/4\), against \(311/4\) from its occupations alone. [Proof and held readings](coherent.py)

## Finite comparisons

| What the observers receive | Inferred energy in contact units | Independent reading |
|---|---:|---:|
| Local stock and three seam parities, aligned phases | 79.54829–79.71348 | \((161-\sqrt3)/2\) |
| Same populations, reversed parked phase | 81.30816–81.47335 | \((161+\sqrt3)/2\) |
| Same populations, neutral location recorded | 80.42902–80.59421 | \(161/2\) |
| Charge arrivals after routing, held mixture of two side parities | 85.53721–85.73558 | \(685/8\) |

Each interval uses a simultaneous 99% bound within its experiment. These are aggregate simulated counts. For the first three preparations let \(q_j\) be the probability of odd exchange parity on spoke \(0j\). Reading the neutral location on one cohort and each parity on a separate cohort gives the exact balance \(E=171/2-33p_b-p_0+\sum_j q_j\). The local experiment uses \(2^{20}\) copies per cohort. Three booked exchanges followed by commissioned stock-conditioned phase settings prepare the two coherent controls. Their populations and original two-receiver signal agree, while their measured energies differ by the largest separation compatible with common populations. [Local meter and counts](parity-balance.json) · [Preparation and calibration](parity_balance.py)

In the finite charge experiment the 9964 seam supplies the two parity standards, with equal sharp energy 86. Observers route that leaf to the birthplace and count the charge there at the same booked action \(1/112\), with electric gain zero. For any classical mixture of these two standards, the arrival probability is affine in the even-parity weight \(w\) and the original energy is \(86.5-w\). Two calibration banks and one held bank of \(2^{55}\) copies each resolve the small probability contrast. The decoder uses the counts, the sharp energy reference and a certified probability error. At sixth order the full material propagation gives separate bounds on its sine and cosine remainders. The observed energy excludes both pure controls and the dephased source. The three-bank calculation covers the selected parity mixture. The seven-bank experiment below treats every four-word input at a fixed exposure. [Count banks and intervals](remote-fringe.json) · [Finite-action reader](remote_fringe.py)

The neutral seam also measures the energy change of a sharp move independently of the arrival counts. Prepare opposite exchange phases, release the full material generator, then read even parity, odd parity or the complement on that seam. The difference of mean parities, divided by two, has initial slope \(E_{\rm moved}-E_{\rm parked}\) for the phase order in the receipt. Leakage into other words counts in the complement. Two short exposures cancel the cubic contribution with a bounded fifth-order remainder. An isolated exchange hand measures each action on separate copies, including an eight-pulse repetition. Transferring this clock reading assumes the same commissioned pulse gain on the reference and the full release.

For the move to \(b\) the local reader gives \([-35.1120,-30.8035]\), containing the fully counted \(-33\). Via the sharp-source relation this predicts a remote \(R\) contrast of 21.8191–24.8710; the two receivers give \(187/8\). The side-move intervals contain zero. Halving the load term on the same aperture gives \([-18.7598,-15.5256]\), containing the altered work of \(-17\). The 16 sample banks use \(2^{24}\) copies each; the four independent reference banks use \(2^{28}\) each. These clocks measure exchange action. Assigning a proper-time unit to the release requires another comparison. [Clock and parity counts](ramsey.json) · [Finite-error derivation](ramsey.py)

## One charge receiver at a finite exposure for every four-word source

The birthplace observer can recover the same five quantities in the local energy balance from binary arrivals of the lower charge. On fresh copies ask for the birth population, the parked population and each of the three odd exchange probabilities in turn. To select a seam's odd probability, give the occupied leaf a commissioned phase of $+\pi/2$, then book that spoke for exchange action $\pi/2$. The common load phase on the two active words is $e^{-4\pi i}=1$. The row of the resulting unitary at the parked owner is a common phase times $(1,-1)/\sqrt2$ on the two ends of the spoke. A full neutral swap puts that marked population at birth. For a sharp population, only the routing is needed.

After this selection, choose one of four stock-conditioned sign masks and one of three cyclic permutations of the unmarked positions uniformly and independently on each copy. The four masks are the rows of the four-dimensional Walsh matrix. Averaging cancels every off-diagonal entry. The cycle sends each unmarked word equally often to each unmarked position and fixes the marked word. The charge reader receives its usual binary arrival alone. For any original density matrix and selected weight $w$, its click probability is exactly
\[
   p=(1-w)p_{\rm rest}+w p_{\rm birth}.
\]
This identity holds for any common subsequent release and charge effect. It follows before specifying any finite exposure or discarding any charge outcomes. The addressed phases, swaps and random choices are part of the apparatus. Its calibration uses two independent banks on sharp birth and uniformly mixed unmarked inputs. The two calibration rates must be distinguishable. Either ordering permits the inversion. [Exact operator identity and seven-bank decoder](finite_balance.py)

A held mixture of two different complex superpositions has original material energy $232/3$, or about 77.3333 contact units. Recording the neutral positions before the basis change would give 77.75. Both apparatus settings below resolve that difference. Each setting uses two calibration banks and five source banks.

| Contacts released after encoding | Copies per bank | Energy from charge arrivals | Certified absolute error for any four-word input |
|---|---:|---:|---:|
| All material contacts at action $1/128$ | $2^{56}$ | 77.12553–77.51333 | 0.19523 |
| Six enrolled contacts at action $1/2$ | $2^{28}$ | 77.24851–77.42034 | 0.08609 |

In the six-contact chamber, the birth arrival probability is 0.058030 on the marked input and 0.006483 on the uniform remainder. Following every dressed exchange closes the chamber on 42 words. Rational propagation checks all 56 sharp charge probabilities and their recorded counts across the two published exposures. For both settings the source energy being inferred uses every original material contact before encoding. The chamber changes the sensitivity of the subsequent charge measurement. [Chamber propagation and error bound](chamber_calibration.py) · [Calibration, held counts and energy intervals](finite-balance.json)

For each seven-bank experiment let $d$ be the absolute difference between the two observed calibration rates, and $\delta$ the common probability error including propagation and count sampling. On the simultaneous coverage event, the affine identity bounds each recovered weight's error by $2\delta/d$. The coefficients in the energy balance have absolute sum 37. The worst-case errors in the table use an independently certified lower bound on $d$ and apply to any fixed input supplied to that experiment. The two sets of seven intervals together have coverage at least $1-28 e^{-8}>0.99$ for independent simulated copies. The decoder rejects an unresolved calibration. The birthplace observer receives only lower-charge arrivals. Local controls acting through that same birthplace encode the five source weights before release.

## Can an exterior electric clock distinguish the same sources?

Take the aligned and reversed preparations whose material energies differ by $\sqrt3$. On separate copies, send their original charged stock around the same enrolled six-edge rim by full dressed exchanges. Only the booked bond is active during each exchange. The tour visits the same vacancies for every neutral alternative and returns every stock to its original owner. Each travelled edge acquires three oriented flux units. The electric field energy changes from $23/18$ to $77/18$ in both sources. A reversed circuit supplies an opposite current with equal work. A six-step out-and-back circuit supplies the sham.

Park further material exchanges and let the field evolve over three joined camera faces. Receiver 1597150010 reads seam 1597150013 and receiver 1597150005 reads seam 1597150007. The first signed departures from sham are $+1/3$ at the nearer receiver's first mark and $+1/27$ at the farther receiver's second mark. Reversing the circuit reverses both signals. With the middle face shuttered neither arrives. Each receiver pairs its flux with its own reference-clock reading at acquisition. Advancing only the far reference by one turn moves its first signed arrival from mark 2 to mark 3. The near mark and both flux differences remain fixed. [Signed tapes and shutter controls](field-control.json)

The equality between the two energy settings extends to every later field appointment on this apparatus. The tour acts identically on the field for each neutral word and restores the material word with the same phase. The subsequent field map and the receivers therefore act on the same field record for every density matrix of the four-word source. This rules out a nonzero timing contrast proportional to the coherent material-energy difference on this parked-contact optical instrument. The monitors resolve the injected current. A Newtonian weighing requires a response shared by exterior clock or released-probe readings on a calibrated radius, including the supports and an independent normalization of the pull. The three-face test gives no such calibration or force measurement. [Field replay](field_control.py) · [Row 26 requirements](../../solutions/row_26.md)

## Source and replay

The source fragment contains 92 original camera rows. Seventy interior owners have complete contact lists. The outer entries witness the last reciprocal ports. Propagation that asks for an undocumented contact list fails. The verifier regenerates the fragment from the full camera bound to Bernhard's tagged weighing. [Camera and public commit](https://github.com/muellerberndt/large-defect-collider/blob/1fe8ebffd533269d62452c7ec92f0a6fc13eb150/docs/LSS/data/player-electric/face.json) · [Extraction](source_patch.py)

From the OPH root, use the retained fragment for the experiments. To verify the extraction as well, pass the identified Collider camera to the source reader.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response
for reader in coherent parity_balance ramsey remote_fringe finite_balance field_control; do
    python -B -m "$pkg.$reader" --verify
done
python -B -m unittest discover -s model/candidate_laws/reciprocal_seam/openwave/row_26/tagged_mass_response
python -B -m "$pkg.source_patch" /path/to/large-defect-collider/docs/LSS/data/player-electric/face.json
node model/candidate_laws/reciprocal_seam/openwave/row_26/tagged_mass_response/field_control.mjs /path/to/large-defect-collider
~~~
