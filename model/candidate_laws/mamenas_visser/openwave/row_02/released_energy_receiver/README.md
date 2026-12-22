# Cold receiver and switching work after optical release

On both archived Mamenas–Visser cycles, an independent cold receiver distinguished the standing upper circular line from both moving magnitudes after the optical grating was disconnected. Both stations found the same peak for either sign of winding. On the hot events the material returned to zero winding, the support took the original signed winding, and the switching store lost the receiver gain within the counting bounds. [Frozen design](DESIGN.md) · [Joint counts](records.json.gz) · [Independent decoder](verify.py)

The release uses the two extended cycles from My Passport at levels 12 and 13. Each station uses both recorded launch phases and retains all 46 source histories. Four bins keep source misses, preparation timeouts, other preparation outcomes and receiver timeouts in the original-start ledger. The conditional hot fractions below count upper circular events among completed receiver attempts following the declared release. [Extended cycle provenance](../extended_cyclic_recoil/README.md) · [Release and receiver acquisition](measure.py)

| Observer comparison | Standing | Winding ±1 | Winding ±2 |
| --- | ---: | ---: | ---: |
| Selected receiver ladder step | 0 | 781 | 1,781 |
| Hot upper-line fraction, refocused switch | ≥0.99953 | [0.87448, 0.89067] | [0.79279, 0.81647] |
| Independently clocked receiver gain | 0 within counting bounds | [0.958395, 0.958471] | [2.185577, 2.185654] |
| Scheduled material phase drop | 0 within counting bounds | [0.957849, 0.959435] | [2.185242, 2.187027] |

Intervals enclose the simultaneous 99% count bounds across both donors, stations, launch phases and relevant winding signs. Frequencies are in radians per padded period. The full hot-line tuning grids retain all outcomes. The separate material-clock drop agrees with the receiver resonance within the finite pulse allowance of at most 0.003446 radians per period. The moving upper-line response is weaker by a factor greater than 1,317 in both controls: letting the switching store run and pausing the material appointments. The zero-gap standing response survives both controls. Cutting the contact gives zero hot events at the matched +2 setting. [Selection, calibration and control bounds](verify.py)

Independent translation readings give $(m,0)$ on the incident material and support, and $(0,m)$ on the hot branch. The supplied relative-position contact preserves the local rung and one recorded material charge. In the metered arm the receiver goes from 0 to $d$ and the switch from 4096 to $4096-d$ in the same terminal record. The support energy gap is consistent with zero. The independently clocked receiver-plus-support gain minus the switch loss lies within ±0.000113 radians per period. The refocused and bare instruments have the same exact count law on this construction. [Contact and explicit switching store](brake.py) · [Finite winding and energy identities](ReleasedEnergy.lean)

The finite energy implication is that material energy loss equals receiver gain minus switch loss plus the net gain in every other apparatus port. The measured terms leave the material loss equal, within the stated bound, to that other-port gain under the full balance premise. The timed switching and preparation controls still need a complete work accounting. The scheduled material phase drop is a resolved frequency observable on the same branch. **OW-02 remains Partial.** To attach isolated kinetic energy, use matched standing and opposite-winding releases with a fixed passive contact, and read the charged arrivals and full work balance on the same events. The opposite windings permit a zero total impulse control without sending momentum to a winding support. [Energy balance theorem](ReleasedEnergy.lean) · [Physical mass-shell premise](../charged_recoil/ChargedRecoil.lean)

## A fixed receiver for two opposite windings

The paired control uses independently prepared releases on each of the archived level-12 and level-13 cycles. It pairs opposite signed windings of equal magnitude and retains the separate preparation refusals of both starts. One receiver ladder is set from the standing and moving period lines on the level-13 standard before the held level-12 comparison. Its gaps are **1.917322596** and **4.372271134** radians per padded period for winding magnitudes one and two. Four independently sampled clock reads put the difference between the two material gaps and the receiver gain within **0.000016** radians per period in every panel. The counting allowance for this difference is 0.000273 radians per period. [Acquisition and calibration counts](passive-pair.json)

The supplied contact couples the moving pair and a cold receiver to the standing pair and the corresponding excited level. It uses a single constant coupling of \(1/128\) per period on each available resonance. It is fixed over the contact window. The branch has total winding zero at both endpoints and two marked carriers at each energy read. At resonance the coupling commutes with the free-energy meter, so equal input and output energy labels follow on every completed event. The two-point switching contribution vanishes in expectation on this contact. A detuned receiver acquires the detuning energy on a hot event, and diagonalizing the fixed two-state Hamiltonian gives the matching mean switch work. The detuning and cut controls isolate the role of energy matching. [Fixed-contact calculation](passive_pair.py)

At 192 periods the two stations recorded hot fractions from **99.21% to 99.68%** among completed moving pairs. Standing pairs and cut contacts give zero hot events. The results use the archived release amplitudes and a supplied energy-basis interaction. An autonomous native implementation of that interaction, including the preparation, control and reset work, is a separate premise. These padded periods use the optical apparatus clock. [Work balance for the single-carrier contact](ReleasedEnergy.lean)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.passive_pair
```

## Matched clock gaps on the 1,000-sweep level-202 center

The replay checks all **24,000** center detector bits. The center's marked port 10 has 20 ordered two-seam paths to distinct receiving ports. Every path has same-sweep saturated bookings on both seams within each 500-sweep half of the archive. The detector test uses the first eligible path with a closing seam and the first without one, selected from the first half by native port order. It uses the reconstructed marked stock at sweeps 48, 500 and 1,000, two prepared clear clock grounds, and a supplied two-contact retained comparison after each archived stop. [Level-202 archive](../../row_11/large_slice/aws_1000_sweep_run.json) · [All paths and joint detector counts](long-native-work.json)

Independent clocks read the same nonzero gaps on the two seams, about 0.880437 for the clear sector and 0.336297 for the marked sector in radians per saturated reference. The experiment retains the heralded input line, both comparison signs, the mark address, and all three final lines. A gain means the lower bound on the sum of the three output readings exceeds the upper bound on the input sum. Each station uses \(2^{28}\) simulated starts per arm and archive stop. At sweep 1,000, both stations show the following fractions of original starts with a mark at the final port and a resolved total dial gain.

| Route | Registered retained turns | Turns held at identity | Relay frame aligned | Aligned, with a total-energy read after the forward alignment |
| --- | ---: | ---: | ---: | ---: |
| 10 → 0 → 7 | 15.976–16.009% | 15.975–16.012% | zero observed, upper bound 0.0156% | 6.849–6.882% |
| 10 → 0 → 1 | 19.625–19.658% | 19.625–19.658% | zero observed, upper bound 0.0156% | 7.029–7.065% |

The intervals enclose both stations' simultaneous 99% counting bounds and use the independent clock intervals in the event classification. The first contact alone conserves the dial sum. The second comparison can change it even with its turn held at identity. The frame-aligned control maps the relay to the second seam's clock frame before the comparison and undoes that map afterward. Its composite instrument preserves the summed dial on each event and retains the **one-quarter** arrival probability. Recording the sum after the forward alignment restores a resolved terminal gain even though the intermediate meter leaves all equal-energy allocations indistinguishable. This measurement changes the subsequent energy statistics. The two rotations and their controller need a separately clocked work store that preserves the tested passage. Attaching the dials to kinetic energy also requires the momentum and full work records. [Acquisition and exact spectral checks](long_native_work.py)

There is a finite obstruction to a single passive additive port meter for all outcomes on these uncorrected paths. Assume equal local spectra in each sector and conservation of the meter through each comparison and turn, conditional on the sign and for every one-mark input. The plus projector \((I+F)/2\) must commute with the sum of the local meters. In a marked-clear pair this equates the two endpoint meters in each sector up to scalar shifts, which the equal spectra fix. The mixed-sector antisymmetric branch has arbitrary three-by-three source amplitudes. For its turn to preserve the common sum, each local meter must commute with the corresponding rotation. The difference before and after each local rotation has trace zero, so the two differences cannot cancel through scalar shifts. A nonscalar Hermitian meter in dimension three has a simple eigenline. A complex eigenline common to two real rotations supplies either a shared real axis or a shared real plane with that axis as its normal. The registered nonzero rotations have distinct axes on all 20 paths. The acquisition verifies the nonparallel axes in exact radicals. Therefore a common passive additive meter on the uncorrected paths is scalar within each sector. [Native rotation formula and clock normalization](../../../SPEC.md#time-read-from-local-seam-completions)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.long_native_work \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
```

The supplied coherent store admits a terminal read on both routes. Across
all 877 deterministic groupings of the seven midpoint work words, every
grouping that distinguishes words on successful arrivals changes their
terminal store records. The four nonconstant groupings that preserve the
accepted records distinguish only failed starts. The one-quarter arrival
rate alone cannot test this effect. [Midpoint grouping replay](MIDPOINT.md)

## A common store through the aligned contact

On both held level-202 routes, two simulated stations read a separate two-ladder work store at the start and end of the aligned passage. The store begins at rung word (8, 4). Each ladder inherits one of the two clock gaps calibrated above. The forward alignment, the second contact and the inverse alignment all deposit into the same store. Its endpoint records agree with (8, 4) on every start at sweeps 48, 500 and 1,000. The arrival and terminal line probabilities equal those of the unmetered aligned passage for each sign pair and each sampled input line. At sweep 1,000 the measured arrival fractions span 24.9976%–25.0014% across both routes and stations, and every terminal dial sum agrees with its input. Each bank uses \(2^{28}\) modeled starts. [Full sign, ladder and line counts](coherent-store.json)

A sharp rung read just after the forward alignment changes the probability law. The terminal store and material dial differ from their initial readings on 50.36% and 59.39% of starts on the two routes at sweep 1,000, respectively. Coupling the store to the two rotations alone also produces nonzero terminal changes. The final charge arrival probability stays at one quarter in both controls. The joint work and dial records distinguish changes hidden by this arrival count.

For an input dial word \(e_i\) and an output word \(e_j\), the supplied operation couples the material transition \(i\to j\) to the store shift \(e_i-e_j\). The shifts telescope along each intermediate history. The finite ladders, with inclusive maxima (16, 8), accommodate all visited words without a wrap. Histories with the same endpoints recombine with the same store word, so the store preserves interference. The aligned composite preserves the calibrated total dial for each sign record, yielding zero final shift. A sharp intermediate read splits the histories by their store words. The endpoint measurement closes the net exchange test for this supplied instrument. Native realization of the coupling, separately measured switching and reset work, and attachment to the signed physical momentum remain open. [Acquisition and finite block identity](coherent_store.py)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.coherent_store \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
```

## Separate switch and reset records

The two held level-202 routes retain the same work-store word, terminal dial law and **25% arrival probability** when the transient sign pointer is reset in either of two ways. Each minus sign first moves one independently clocked quantum from a switch supply into the pointer. The pointer copies that sign to a separate public register. The recovery arm returns the quantum to the supply and the dumping arm deposits it in a reset receiver. Both arms leave the pointer cold. The exact mean debit is **three quarters of a quantum per original start**. The supply recovers that full amount in the first arm and the reset receiver gets it in the second. These work records distinguish the two controllers even though the charge and dial records agree. [Protocol](CONTROL_RESET.md) · [Joined work and detector counts](control-reset.json.gz)

At sweep 1,000 the dumping arm's mean switch debit lies in **[0.21370, 0.21471]** and the reset gain in **[0.21373, 0.21469]** across both routes and simulated stations, in radians per comparison period per original start. The reset gain minus the switch debit is within **±0.00078** in the same units. The simultaneous 99% bounds combine the sign counts and separate clock intervals. The material work ladders end at (8, 4) on both routes at 48, 500 and 1,000 sweeps. The material dial sum is conserved in the ideal matched construction. Independent clock intervals bound the change on its supported terminal records within **±0.00054 radians per comparison period**. The public sign memories are kept, and the reset returns the temporary pointer to ready.

The controller uses reversible one-quantum exchanges between the pointer and either ladder. For each public sign pair the additional meter words are fixed before the material reader fires, so they contain no information about which coherent relay history led to that sign pair. The two endpoint work words therefore add to the same total for either reset, and neither read changes the aligned material interference. This implements the guarded work identity for the supplied pointer circuit. [Finite balance](ReleasedEnergy.lean) · [Register permutations and interval replay](control_reset.py)

On the same releases, a second terminal setting interferes the relay and last address while retaining all three ordered local lines. With a signed phase challenge of ±π/4, the plus-minus aperture mean is exactly $s_2\sin(\pm\pi/4)/8$ per original start for each fixed pair of contact signs, where $s_2$ is the second sign. Its magnitude is **8.8388 percentage points** for either reset arm. The two aperture alternatives have the same total dial word. Copying the endpoint address removes their cross term and gives zero signed contrast. The joint work and aperture records close this compatibility test. An independently calibrated longitudinal momentum and a free-material energy increment on the same release, including the work of the native actuator and any applied challenge, remain open. [Earlier signed-aperture construction](../../row_11/large_slice/same_arrival_recoil/README.md) · [Momentum and energy premise](../charged_recoil/ChargedRecoil.lean)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.control_reset \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
```

The follow-up ranges five-port loops from this same receiver, compares signed kicks with a separate support and reads the supplied guide's kinetic gap against its kick battery. Native position records give the same law for both signs and zero. The guide's two nonzero recoil magnitudes give disjoint ordinary-shell masses in the ranged chart. [Ranged release, impulse and flight comparisons](../ranged_release/README.md)

## Original detector replay

The uncompressed single-carrier detector receipt has SHA-256 **61071f99ddac5ca4b31f1bbcb9a32fc47f5ba7c1a6c960fea2822499354b564d**. Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.released_energy_receiver.measure
.venv/bin/python -I -B -W error model/candidate_laws/mamenas_visser/openwave/row_02/released_energy_receiver/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/released_energy_receiver/ReleasedEnergy.lean)
~~~
