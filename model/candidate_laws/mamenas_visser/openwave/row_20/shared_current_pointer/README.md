# Two observers recover a signed gateway current

Two observers compare four classical outcomes, one pointer read and one local phase read from each end. At an open gateway on the archived marked source, their mixed pointer settings recover a shared current of −1 calibrated rung per enrolled source for the left launch and +1 for the right launch. Either pointer alone gives zero current. A sharp sign read, erased pointer coherence, source removal and ordinary product delivery each give zero. The phase-coherent routing is supplied by the apparatus. The production formation interface still emits its committed comparison and terminal words. [Protocol and falsifiers](DESIGN.md) · [Native formation check](../native_phase_reference/README.md)

## The records each observer can read

At the same booked exchange, the apparatus writes route labels into two individually addressable pointer bits, with both bits zero for the keep route and both bits one for the SWAP route. It retains coherence between those labels. Reading X on both bits and comparing their product recovers the sharp SWAP sign instrument. Reading X at one end and Y at the other gives the two opposite coherent exchanges, tagged by the product of the separately recorded outcomes. Each mixed setting gives four equally likely pairs of pointer outcomes. Each individual endpoint, including its local energy and phase laws, agrees with the registered half-exchange when the other observer's record is unavailable. [Registered half-exchange control](../live_comparison_specimen/README.md)

On admitted releases, each endpoint also reads material X or Y in one selected ground-to-rung plane. The unused rung has an explicit outcome. In the ordered one-occupation plane \((|n,0\rangle,|0,n\rangle)\), the two-end current \(i[H_R,S]\) is \(n/2\) times the difference between the material \(X_LY_R\) and \(Y_LX_R\) parities. Weight those parities by the product of the pointer outcomes and sum both planes. The exact identity verifies the current using local reads and a later comparison. It requires neither a directly shared quantum meter nor access to an unobserved branch. [Finite identity and cancellation when one pointer is unavailable](SharedCurrentPointer.lean)

## Held words, delayed pickup and energy

The replay uses the archived marked preparation from both directions, two fixed ordinary words at each of 16 held dates, and independently calibrated copies of reference seam (1,8). The 384 bookings cover immediate and three-visit rolled releases at appointments 1, 3 and 4. Across the 512 open mixed-setting arms the signed current magnitude ranges from 1.0548818031 to 1.9997692182 rungs on copies admitted by the source herald. Including source refusals gives magnitude 1 per enrolled source. The supplied exchange first delivers at appointment 1, or at appointment 4 after the three independently timed visits. Before its appointment the current and pickup are zero.

On separate identically prepared copies, the end observers reproduce the full prior joint energy and each local phase law. The pickup gains half a rung per enrolled source after the exchange. The previous sharp-meter experiment books that gain against the donor debit and local turn reserves. In this construction the two routes commute with the sum of marked endpoint energies. The receiver phase between the positive rungs still rotates by −0.836527968537 radians at the delayed pickup. Individual endpoint energy reads and the ground-to-rung phase reads use separate copies. [Source preparation, reserve meters and rolled clock](../live_comparison_specimen/README.md)

The receipt gives 131,072 draws from the computed law for each material analyzer setting. For the admitted, joined current, the largest deviation from its expected value is 0.014473 rungs, inside the simultaneous 99% half-width of 0.047441. The count bound uses the range of each signed parity and the two rung weights. [Paired local counts, held bookings and controls](records.json)

This closes the finite implication from a phase-coherent shared route and local phase reads to the tagged current at the marked gateway. To use the implication for native transport, the ordinary process must expose the phase-coherent route or an equivalent reachable comparison specimen before commitment. The native proper range and static force implications remain open. OW-20 remains Partial.

From the RER root, replay these local instruments and check the exact identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.shared_current_pointer
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_20/shared_current_pointer/SharedCurrentPointer.lean)
~~~
