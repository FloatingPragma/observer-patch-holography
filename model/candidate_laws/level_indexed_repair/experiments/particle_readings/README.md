# What can Ada and Bea follow?

27 December 2026 · [Level Indexed Repair v0.1](../../RULE.md) · [Reader](read.py) · [Receipts](record.json)

**Ada and Bea can follow one unit of excess across four consecutive transfers.** In their own books they can also point to an earlier encounter where either of two assignments to the exits fits every record. No mass, spin or particle count is identified.

The observers are Ada at triangle 0, lane 0 and Bea at triangle 3, lane 1. Take complete Levels 1 and 4 with placement 1, hand seed 1477, four units per working register, ordinary priorities and no mounted instrument. Compare their local books conservatively through each last confirmed credit, inclusive. The analysis matches original contact identifiers and both endpoint readings. No computation step dates a contact. It makes a retrospective comparison of the two books, with no claim that either reader received this analysis or the other’s full traffic log. Run `python3 -B read.py` here. All Level 1 cases also match the independent scalar executor.

## 1 · What a single transfer preserves

After j receipts and d payments a working register can spend exactly its opening stock minus one, plus j minus d. This follows by induction on its journal. If that quantity is zero, a credit brings it to one. If the very next entry is a debit, the quantity returns to zero. Thus the incoming excess accounts for the entire outgoing excess. No assumption about which physical counter was retained is needed. A relay that swaps the new counter with the one held locally gives the same records.

## 2a and 2b · Two clocks and one matched passage

On Level 1 the shared prefixes extend to Ada credit 577 and Bea credit 579. Here is one retrospective example from their interior.

| At the observer | Incoming contact | Outgoing contact | Spendable before, after receipt, after payment |
|---|---|---|---|
| Ada 505 | 4/1, side 2, send 168 | Ada, side 1, send 170 | 0, 1, 0 |
| Bea 510 | Ada, side 1, send 170 | Bea, side 2, send 171 | 0, 1, 0 |
| Ada 506 | Bea, side 2, send 171 | Ada, side 2, send 170 | 0, 1, 0 |

The final payment goes to 8/1. Bea’s latest Ada stamp on the middle receipt is 505. Ada’s latest Bea stamp on the return is 510. The matching identifiers join the local presentations. The numerical ordering of 510 and 506 carries no elapsed time between readers.

Counting every maximal sequence of linked contacts inside these two prefixes gives 105 two-contact, 13 three-contact and 20 four-contact sequences. On Level 4 the corresponding counts are 528, 70 and 44. These are counts of passages meeting a reader criterion. They depend on the two chosen observers and their endpoints. They give neither the lifetime of an excitation beyond the two books nor the number of particles present.

**Control at the same detector.** On Ada’s credits 503 and 504 she receives two units before spending either. Then she pays 8/1 and 4/1. All four packets contain every source label. Assigning the first receipt to either exit leaves all recorded quantities unchanged. The rule never consults the assignment, so induction gives identical later answers. Even the isolated passage is consistent with a local disturbance being successively relayed. Withholding the fifth source label changes the packets from mask 31 to 15 on the passage while preserving every contact, clock stamp and isolated link in both observed Level 1 books.

**Control for an apparent line.** With four units both readers initially see one direct receipt per three credits. Ada’s first non-three gap runs from 355 to 357. With two units Ada’s first three direct receipts are 1, 5 and 7 instead of 1, 4 and 7. A run of full three-door visits at all her neighbours forces one receipt per neighbour per three credits in priority order. This accounts for the regular part. A local pointer advancing every third credit is likewise an installed clock.

## What a particle claim still needs

The [particle paper’s excitation test](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L152) requires distinguishability from an empty preparation at arbitrarily late visits. The [spectral test](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1216) needs a persistent line with nonzero detector response across momentum settings on a calibrated clock. These finite observations establish neither. The [mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean#L70) takes mass as an input.

A first discriminating follow-up would compare a localized extra grant with a matched sham, timing two independently responding receivers on the same calibrated reference. Repeat with a different donor rate. Test for a frequency in the difference that follows the preparation across receivers and survives the traffic change. Only then try to assign momentum from independent bearings and ranges and predict a held frequency. An absent line with unknown detector sensitivity would leave the mode unresolved.
