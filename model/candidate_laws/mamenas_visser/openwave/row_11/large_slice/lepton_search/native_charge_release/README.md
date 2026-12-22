# Does the original X source send a conserved charge to the next owner?

At the first shared booking, the donor’s two-port orbital comparison decreases by **0.03823645** and the peer’s increases by **0.03781949**. The changes nearly cancel. Preparing an orthogonal donor exposes the problem with interpreting that coincidence as a current. At the same posted booking the receiving comparison increases by exactly the same amount for X, Y and Z. A separate meter for the calibrated Coulomb-source unit gives **zero signed displacement**. The candidate remains a charged source at the donor. Its release as a freely moving electron remains open. [Numerical receipt](records.json) · [Original X charge calibration](../electron_spin_charge.md)

## What the two observers compare

Owner A is archive row 6,396,870, donor port 8. Owner B is row 6,396,871, receiving port 10. The first active inter-owner booking follows the first sweep’s 30 internal contacts. Both owners recorded the same eight-shot bank 0x03, with two minus signs. The replay checks the original bank and reader bytes for the first two sweeps against the pinned capture. Its digest and S3 object are in the receipt. The shared booking dates the measurements without converting the native clock to seconds. The archive contains comparison banks and reader clicks. The regional filters, counting pointer and work stores below are executable instruments applied to the replayed preparation. The tables give finite-instrument probabilities. [Archive capture and checks](../SHARED_SPECTATORS.md) · [Replay](measure.py)

The regional orbital instrument asks whether the orbitals on ports 8/9 at A and 10/2 at B give odd exchange parity. It ignores the port’s marked/clear sector. Each observer compares their local probabilities on matched repetitions prepared immediately before and after the contact. These marginal rates require separate preparations from the simultaneous signed-current assay below.

| Donor launch | A odd-rate change, posted | B odd-rate change, posted | A change, fresh bookings | B change, fresh bookings |
| --- | ---: | ---: | ---: | ---: |
| Original X | −0.03823645 | +0.03781949 | −0.02837084 | +0.02833207 |
| Orthogonal Y | −0.05083710 | +0.03781949 | −0.06603484 | +0.05516758 |
| Orthogonal Z | +0.08907355 | +0.03781949 | +0.11177510 | +0.05355040 |

“Posted” fixes the original shared count in every replay. “Fresh bookings” integrates all nine possible counts with each launch’s own eight-shot binomial law. The peer can distinguish launches in aggregate through the booking count. Under Z both owners’ mean rates increase, so this meter fails additive continuity on the enrolled preparations. The arithmetic uses model probabilities and the stored values are rounded to ten decimal places.

## Charge, direction and provenance at one booking

Both endpoints read the marked-sector projector calibrated by the OW-08 Coulomb clock. Its measured gain is 0.1815927514. Each unserviced port contributes the same background before and after the contact. An additional counting pointer couples to B's charge on entry and exit. Its signed displacement is measured in the same finite unit. A separate X filter follows the calibrated donor orbital through the announced local turn. The pointer, endpoint sectors and terminal tag can be read jointly. The pointer has its own register but shares the charge calibration. Physical electric sign and SI conversion remain open.

| Preparation at A / B | Service | Chance of +1 | Chance of −1 | Directed current with arriving X tag |
| --- | --- | ---: | ---: | ---: |
| Original marked X / original marked peer | Ordinary | 0 | 0 | 0 |
| Original marked X / original marked peer | Retained comparison | 0 | 0 | 0 |
| Original marked X / cleared peer | Ordinary | 0 | 0 | 0 |
| Original marked X / cleared peer | Retained comparison | ½ | 0 | ½ |
| Orthogonal marked Y / cleared peer | Retained comparison | ½ | 0 | 0 |
| Cleared source / cleared peer | Retained comparison | 0 | 0 | 0 |
| Cleared source / original marked peer | Retained comparison | 0 | ½ | 0 forward |
| Cleared A / marked X at B | Retained comparison | 0 | ½ | ½ reverse |

Here +1 means gain at B and an equal loss at A. A cleared peer keeps its original orbital. Retaining the comparison projects the two-port wave onto the symmetric or antisymmetric exchange outcome and applies the posted turn on minus. The event probabilities include both outcomes with their natural weights. On the original preloaded peer the X filter alone clicks with probability **0.61997709** under ordinary service even for a Y or blank donor. This is a measurable false positive for provenance. The retained, clear-peer control shows that the same instrument can resolve an actual source-tagged charge crossing between different owners. Seven preparations, two services and nine posted settings give **126** instrument checks.

Two additional calibrated five-rung stores resolve work by the posted orbital turn on its own ordered eigenphase ruler. Either endpoint’s turn leaves its pointer unchanged for all incident orbitals at this booking. A separately supplied ground-to-top pulse debits its pointer by two rungs with unit probability. These meters cover local turns. Physical free energy, apparatus work for preparing and reading the comparison, and free momentum still need independent calibration. [Five-rung store construction](../../mass_calibration_leptons/bridge_work.py)

## A bound for distributed charge under fixed ordinary bookings

On the heralded sector inventory a fixed posted word acts separately at the two owners. Let each owner compare an arbitrary fixed regional Hermitian meter before and after its local unitary. Either owner can prepare a stationary reference for the turn, such as an eigenray. Suppose the sum of the two local expectation changes is bounded by ε for every independently allowed pair of regional preparations, including the stationary references. Holding B stationary bounds A’s change by ε. Holding A stationary bounds B’s change by ε. Exact additive conservation therefore gives zero regional expectation change, even when each local meter compares several ports. If this identity holds on the full regional Hilbert spaces, equality of the Hermitian expectation on every preparation gives operator equality there. [Machine-checked exact and finite-error implications](RegionalCurrent.lean) · [Native posted service](../../../../../../../experiments/mamenas_visser_formation/dynamic_slice.py)

The two-port orbital meter at the original bank has a worst-case additive residual of 0.64584743 on the extended two-qutrit regional tensor code. The table above already gives a counterexample using the ordinary product preparations. The bound applies to comparisons with independent local preparations and stationary references on each tested word. It leaves open effective charges defined on restricted correlated preparations, comparisons involving a shared link, and charges conserved after averaging source-dependent bookings. The independently read odd exchange meter failed the last test on the supplied Z launch as well. OPH’s finite hopping-current theorem uses a specified hopping path on its twelve-port seam complex. Attaching this inter-owner measurement to that construction would require identifying the path, its load and corresponding current. [OPH seam charge continuity](../../../../../../../../Lean/Screen/SeamChargeContinuity.lean)

## Replay

From the RER root, run the first command with the repository Python environment. Run the second command from its Lean directory.

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.native_charge_release.measure --check
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/native_charge_release/RegionalCurrent.lean
```
