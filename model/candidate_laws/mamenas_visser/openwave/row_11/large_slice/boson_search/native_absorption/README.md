# Absorption of a neutral two-port excitation

At the first booking from owner 7,961,444 port 8 to owner 7,961,449 port 10, an apparent donor energy loss and receiver energy gain can occur in the same replay. Reading a separate work store at each endpoint accounts for every such event under the ordinary posting. Retaining the signed comparison on the materials transfers a full prepared clock gap on one start in four. This tests one candidate absorption mechanism. The free photon premise remains open.

## What the observers record

The archived enrollments verify both owner addresses and protected sectors, 60 first-sweep internal sign bytes, the common external byte 42 (three minus results), and both terminal click words at each owner. Replaying the internal word supplies the incoming material for the source and receiver. Port 1 is the lowest-numbered clear neighbor of donor port 8. The source energy reader covers both ports, and the receiver reads port 10. The archive contains the sign and click records. The clock, energy, and work readers below are additional replay instruments. [Original enrollment and records](../photon_routes_records.json)

At each owner, a separate bank of clear stocks on internal seam (0,1) calibrates a count-three reference turn. The reference includes the enrolled clock port at that owner. X and Y interference readers on two adjacent rung pairs use 524,288 trials per quadrature. Simulated donor gaps read 0.72797 and 0.73021 rad per reference turn. Receiver gaps read 0.72987 and 0.73015. A simultaneous 99% sampling bound is ±0.00751 rad per adjacent gap. The finite model gives 0.73001955 rad for either gap. The same oriented reference is installed on the participating material ports as part of the apparatus. The source and receiver clock readings establish a matched model standard. Translating it to mechanical energy requires identification with the observer's physical time generator and a time unit.

The prepared collective source contains one upper-rung excitation coherently shared between ports 1 and 8, with port 10 in its ground rung. A phase comparison on separate copies sorts the symmetric and antisymmetric source combinations with probabilities one and zero. Reading the donor's initial total leaves this superposition intact. The ground blank places all three ports in their ground rung. A third arm uses all three reconstructed incoming stocks in the same apparatus.

For each start the observers read the initial donor total and receiver rung. If the retained comparator is installed they keep the material sign too. They then read the final donor total, receiver rung and both local work stores. Each five-rung store starts on rung two. The turn acts unitarily within complete shells of material plus store energy. The outgoing store reading gives work supplied to that endpoint as its initial level minus its final level. Each recorded tuple obeys

$$
 (E_{D,i}-E_{D,f})+W_D=(E_{R,f}-E_{R,i})-W_R .
$$

A positive common value is the transported excitation on that trial. Both local postings are metered, including turns that change the material's measured level. This apparatus checks turn work on the booking. Source preparation, calibration and reinitialization costs over repeated starts have a separate scope. The sharp work stores can dephase a material superposition. Identifying these added stores with a native physical work record would require an independent measurement. [Finite work-store implementation](../../mass_calibration_leptons/bridge_work.py)

## Same-booking results

All entries are exact channel probabilities up to floating-point rounding, conditional on the archived posting. The middle column requires both a raw loss at the source and a raw gain at the receiver. The final column requires equal positive energy after subtracting the local work on that same trial.

| Incoming material | Instrument | Raw loss and gain | Positive corrected transfer |
|---|---|---:|---:|
| Archived stocks | Ordinary posting | 0.00004245 | 0 |
| Archived stocks | Retained sign on material | 0.15402109 | 0.15635237 |
| Collective source | Ordinary posting | 0.00003286 | 0 |
| Collective source | Ordinary parked | 0 | 0 |
| Collective source | Retained sign on material | 0.25000818 | 0.25 |
| Collective source | Retained sign, posting parked | 0.25 | 0.25 |
| Ground blank | All four instruments | 0 | 0 |

On the prepared retained arm, each parity sign contributes 1/8 of all starts. The corrected energy on those events is two rungs, or 1.46003910 rad per reference turn. On 0.24596311 of all starts the observed source total goes from two to zero, the receiver goes from zero to two, and both stores still read two. The retained archived-stock arm delivers forward and reverse transfers with equal probability and zero signed mean within rounding.

## What follows on this cut

Conditioned on the booked count, the ordinary clear material gate posts one local turn at each owner. Each local turn separately preserves its material-plus-work reading, and the spectator stays at the donor. This gives zero corrected transfer for every initial material input under this meter. A changed input can change the sign-bank distribution. Direct enumeration at all nine possible posted counts gives zero ordinary transfer and 1/4 retained full-gap transfer for the collective source, so count reweighting cannot change those conclusions.

The retained projector exchanges the two addressed ports coherently. Their matched clock sum commutes with either parity projector, establishing the premise of the finite unread-comparison theorem for this prepared dial. Its implication is preservation of the total on summing both outcomes. The local endpoint readings establish which signed trials moved positive excitation to the receiver. The stronger full-register wire implication requires an intertwiner on its stated source and recipient, and physical generator identification requires the corresponding observer-time flow. Neither follows from matching two reference gap readings alone. [BookedWork.unread_comparison](../../../../row_02/balanced_work/BookedWork.lean) · [MatchedWire.export_eigenspace and source_gap_unique](../../../../row_08/matched_clock_wire/MatchedWire.lean)

The ordinary comparison bank can still transmit information through its input-dependent common posting. The result excludes work-corrected energy transfer at this ordinary gateway under the declared source, readout and posting model. Other collective source observables, later multi-owner histories and a genuinely native work or absorption record remain candidates. Joining a native received energy to a transported momentum, two transverse modes and gapless dispersion on the same freely propagated excitation remains necessary for the proposed photon identification.

From the repository root, run the following command to verify the complete checked receipt. Add `--write` to regenerate it. [Receipt and all posting controls](receipt.json)

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.native_absorption
```
