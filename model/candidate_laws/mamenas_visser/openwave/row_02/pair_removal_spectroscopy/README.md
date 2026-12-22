# An echo measurement of the change in removal energy

Compare removal of the same source with the other copy absent and held. If both runs reach the same physical reference and the apparatus changes are accounted for, the difference reads the four-load connected work directly.

$$
(W_{11}-W_{01})-(W_{10}-W_{00})
=
(W_{11}-W_{10})-(W_{01}-W_{00}).
$$

The two expressions correspond to the two removal orders. This comparison carries no 511 keV input. After physical calibration, a zero result and equal single-copy increments would give the 1,022 keV prediction from one 511 keV anchor. [Finite implication](RemovalEcho.lean) · [Protocol](DESIGN.md)

## The operation and its calibration

For each calibrated orbital line $j$, the supplied converter pairs two alternatives. One has marked material and the neutral register dark. The other has the corresponding clear material and the neutral register excited. The gate rotates the two alternatives with a common exchange generator $X_j$. It acts on all three orbital lines and is the identity outside these six basis rays. One pulse is $\exp(-i\pi X_j/4)$ on the two-line block. Two such pulses exchange the alternatives with the same phase in both directions. The last pulse uses the inverse first pulse. The transition energies play no part in setting the pulse area. [Full material/reference matrix and detector acquisition](measure.py)

Calibrate the neutral receiver against independent Ramsey counts. The two laboratories place its spacing in **[0.28503, 0.28606]** radians per reference period. On each orbital line, verify both single-pulse splittings and both double-pulse transfers by preparing and reading the sharp alternatives. Then compare the midpoint's relative phase in two quadratures at zero delay. The matched-axis phase lies in **[−0.000864, 0.000696]** radians. Rotating the midpoint axis by 0.17 radians keeps both transfers complete and changes the measured phase to **[0.33915, 0.34083]**. This distinguishes the phase-sensitive interchange from an occupancy-only check. [Original calibration and removal counts](records.json.gz) · [Count-only checks](test_removal_echo_records.py)

During the free dwell, the acquired phase is the removal gap relative to the known receiver plus a terminal pulse phase. In the echo run, the midpoint interchange makes both branches spend equal time in each alternative. Their two half-dwell factors are identical, so the remaining phase is the terminal pulse phase on the same material. Subtract its loaded-minus-blank difference from the free one. The two runs must use the same terminal pulse and independently verify the relative phase of the midpoint. The finite mismatch bound carries any remaining calibration error into the measured work difference.

## What the controls resolve

The initial check uses the same two authenticated level-13 singletons as the separated work audit. It keeps all three unfiltered orbital populations, both active-station choices, zero delay and three positive delays. At the full reference-period delay the qualified echo gives the following envelopes over both active sites and both simulated counting seeds. These are simultaneous 99% counting bounds in radians per reference period for the supplied detector laws.

| Inserted control | Subtract the separate control run | Subtract the same-material echo |
| --- | ---: | ---: |
| Zero connected work | [−0.01213, 0.01160] | [−0.01824, 0.01733] |
| Pair energy shift +0.23 | [0.21816, 0.24145] | [0.21233, 0.24723] |
| Timing shift shared by material and reference | [−0.01167, 0.01153] | [−0.01754, 0.01807] |
| Timing shift on the material read only | [0.21821, 0.24098] | [−0.01720, 0.01722] |

The separate reference removes the shared shift. The same-material echo also removes the material-only terminal shift. The qualification uses exact finite gate phases; a physical version would propagate the phase mismatch measured in the apparatus. [Earlier separated source support](../local_rest_work/README.md)

## The level-202 source supplies a real enrollment point

The leading orbital-X electron-like candidate is at core row **6,396,870**, port **8**. Its reciprocal gateway joins row **6,396,871**, port **10**. The stored archive excerpt gives a marked gap of **0.22738553 radians per one-negative turn**. Both nominated downstream orbital receivers are marked. The terminal-role assignment depends on the supplied analyzer, whose alternate axes leave the lead candidate unresolved. Use this archive site to enroll the conversion test without taking the electron label as a calibration. [Particle-family and assignment controls](../../row_11/large_slice/PARTICLE_FAMILY_ASSIGNMENTS.md) · [Gateway and marked-spectator work records](../../row_11/large_slice/lepton_search/SHARED_SPECTATORS.md)

The source replay uses the actual marked stock and all nine gateway settings. Both sector off-diagonal blocks and the retained total-inventory commutators vanish. In the same gateway frame the supplied converter's echo resolves the planted +0.23 shift in **[0.21451, 0.24497]** at the one-period delay. The material-only timing control covers zero in **[−0.01469, 0.01577]**. The archive provides the source, geometry and native clock input to this test.

The prepared collective current comparator realizes the twelve generators and all brackets of the Standard Model Lie algebra. Its two logical branches have the same physical sector occupancies. A shift that depends only on total marked inventory therefore contributes the same phase to both branches and drops out of the relative-phase counters. The comparator gives a design for reading coherent relative phases. Using those readings to calibrate this conversion requires a demonstrated coupling to the enrolled source and energy reference. [Particle search](../../row_11/large_slice/PARTICLE_SEARCH.md) · [Collective current operations and fixed-occupancy code](../../row_11/large_slice/COLLECTIVE_PORT_CURRENT.md#which-finite-premises-the-comparison-realizes)

Ordinary native service and retained mark transport keep the material count, including when a mark is moved into a reservoir. The supplied neutral conversion swaps a marked/dark configuration with a clear/excited configuration and changes that count. A charged reservoir gives another test if its reference cost is independently calibrated at each load. Both routes require a measured dwell clock on the coupled preparation, a matched material reference and a complete account of apparatus work. The native rest-energy inference is Partial. [Native inventory test](../rest_work_boundary/README.md)

## Does mixing a finite reservoir calibrate its loading work?

On the cell of the archived level-202 donor at row 6,396,870, hold source port 8 empty and stage a half-filled, connected bank of four, six or eight other ports. Read the occupations of reservoir port 1 and test port 3 after 1,024 uniformly offered internal contacts. Port 3 represents the second load in this calibration test. Each retained comparison has independently checked sign and destination probabilities. The calculation propagates an initially sharp occupation pattern. Its two-port probabilities agree with the uniform distribution within the fixed inventory to less than $10^{-10}$ on all three panels. Two simulated stations independently sample those four outcomes. Delivering the original material after each comparison preserves the sign probabilities and fixes the entire initial occupancy pattern.

Write $O=P_{00}P_{11}/(P_{01}P_{10})$. At a common inverse temperature $\beta$, common chemical activity and equal controlled multiplicities, Gibbs weights give $O=\exp[-\beta(C_1-C_0)]$. The activity and normalizing factors cancel. Two supplied bath controls with different activities resolve odds of one and one half for penalties of zero and $\ln 2$ in thermal units. The native reference circuit instead permits only rearrangements of its staged inventory. Its symmetric transition matrix connects all placements within that inventory. For $m$ marks on $2m$ sites the stationary odds are $((m-1)/m)^2$. The station intervals enclose **1/4, 4/9 and 9/16**, respectively. The ratios change solely with the number of available placements, even with zero assigned interaction energy.

An offset depending on the whole bank's inventory leaves every such comparison unchanged. These repeat preparations qualify a finite-reservoir control for loading spectroscopy. Applying the Gibbs relation to complete rest work requires independently measured forward and reverse charging on the same apparatus, including its reservoir and controller. The 511 keV anchor therefore supplies no separated-pair energy reading here. [Simulation and controls](reservoir_odds.py) · [Four-outcome counts](reservoir_odds.json) · [Finite relocation identity](NativeReference.lean) · [Activity cancellation](../../observer_atlas/smart_batch/ObserverComparisons.lean)

Replay from the repository root with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.compare 02`.

## Native exchange with an independently clocked charged reservoir

At the enrolled row 6,396,870, a retained plus sign on seam 1–8 compares leaving the archived mark at port 8 and moving it to vacant port 1. Keep both outputs coherent until the final exchange-sign read. At each intermediate appointment, book seam 3–8. On a negative sign, the native one-negative turn acts on both endpoints. Require the clear witness at port 3 to return to its original axial ray. That ray is orthogonal to the clear circular reference at port 1 and to the entire marked triplet. In both placement alternatives the return read removes the witness-exchange amplitude and keeps one half of the local turn amplitude. The initial orbital at port 8 comes from the archive. The clear circular reference and the witness ray are prepared. The comparison keeps all opening refusals, dwell refusals and terminal signs on the original denominator. The witness return uses fresh copies at each appointment. [Acquisition and interventions](native_reference.py) · [Observer counts](native-reference.json)

Two simulated stations independently calibrate the clear circular reference at about **0.38124 radians per retained visit** and the marked orbital spacing at **0.14562**. Separate clock and orbital counts forecast the held terminal plus-minus contrast. At three visits the measured contrast is about **+0.375** in both load contexts. Copying the mark's address before the dwell removes the fringe. The second copy is represented by a separately held occupancy. A planted phase of 0.23 radians per visit conditional on that load and on the mark remaining at port 8 changes the contrast by **[−0.61803, −0.60126]** across the two stations. The native loaded-minus-unloaded interval is **[−0.00723, 0.00948]**. A phase of the same size conditional only on two total marks leaves the full detector law identical. The intervals are simultaneous 99% counting bounds for the signed contrasts under the simulated detector laws.

Let $E(a,b,r)$ be the complete energy with active source $a$, held source $b$ and reservoir $r$ each vacant or occupied. The exchange compares $G_b=E(1,b,0)-E(0,b,1)$ in each context. The desired connected rest work equals

$$
(G_1-G_0) + (C_1-C_0), \qquad C_b=E(0,b,1)-E(0,b,0).
$$

The missing calibration is the change in the reservoir's **loading cost** $C_1-C_0$. Its orbital spacings compare levels within an occupation class. Charging it changes the total count in the two preparations used to define $C_b$. Both alternatives in each exchange have total $1+b$, so adding $F(N)$ to the complete energy leaves either relocation record invariant and shifts the loading-cost contrast by $F(2)-2F(1)+F(0)$. A separately established local-energy theorem covering the complete reservoir and apparatus costs would also fix this contrast. The registered comparisons establish the native coupling and the orbital calibration. **OW-02 is Partial for complete rest work.** [Checked reference identity and invariance](NativeReference.lean) · [Finite native record boundary](../rest_work_boundary/README.md#finite-boundary-of-the-native-measurement)

## Reproduce

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.pair_removal_spectroscopy.measure
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.pair_removal_spectroscopy.native_reference
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_02/pair_removal_spectroscopy
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/pair_removal_spectroscopy/RemovalEcho.lean)
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/pair_removal_spectroscopy/NativeReference.lean)
~~~
