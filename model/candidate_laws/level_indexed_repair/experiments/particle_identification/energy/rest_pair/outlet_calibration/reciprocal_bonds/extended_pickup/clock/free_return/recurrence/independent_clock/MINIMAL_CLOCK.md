# Can a second clock touch the weighed flight without changing its payments?

**2a and 2b · OW-03 · bounded Level 202.** Observer N hears two replies from K. One extra grant at I leaves N’s first nine payment entries unchanged, then adds two remote exchanges between N’s fourth and fifth receipts. K can tell that its earlier traffic changed. A counting argument explains why a clock cannot reach this flight while preserving all directed counts of the separate runs.

## What N can time

Use the [seventeen payments](../README.md) after release of the [weighed B preparation](../../../../README.md). Keep both extra residents, all nine door purchases and the parked setup deliveries. The sole surplus starts at N. Compare three copies. To run I alone, park the surplus at N before giving I one grant. For the joint run give I the same grant and leave the surplus at N. All grants precede release. Ordinary service then continues to settlement with no further commands.

| Free preparation | Transfers | Payers at N in order |
| --- | ---: | --- |
| N alone | 17 | K, B, Z, K |
| I alone | 9 | K |
| N and I | 25 | K, B, Z, K, B |

The [record and native check](minimal_clock.py) covers collars of widths three and five, both receiving priorities and both traversal orders. This is a follow-up selected by inspecting the narrow collar. The two K replies arrive at N’s post-release receipts **1 and 4** in both runs with the B surplus. On the joint run, N’s next outgoing payment reaches B. Compare the paired issues and receipts between N’s fourth and fifth incoming payments.

**N → B → I → X → I → B → Y → B → N**

I (32674315) gets a reply from X (32674404). B (32674330) then gets one from Y (32674325). Neither solo run contains either call. Each arrow matches both books, and each intermediate observer sends after receiving. N is 32674335, K is 32674328 and Z is 32674332. These ordinals count only entries after release.

A single added grant is the smallest positive independent deposit in this comparison. The two returns depend on both preparations. The joint counts include at least the counts of each separate run taken individually. Relative to their **sum**, nine directed contacts lose one payment each and eight gain one each. K’s second receipt comes from 32674317 in place of N. Equal early entries at N alone would miss this disturbance.

## Why a completely separate payment clock cannot do this

Fix the opening and doors. Use the resting residents, including one unit at N, as the common base. Add one grant at N for the measured flight, any finite nonnegative allocation of grants for the clock, and both additions together for the joint release. Require free settlement on each copy, with no removals, further grants, external door adjustments or stops. Compare the books after release. Suppose the joint count on **every directed contact** equals the sum of the two solo counts. Even interleaving the unchanged books would need this weaker condition.

1. The flight ends by filling the vacant home E (32676882). Its final balance is one. By local conservation and count addition, the joint final balance there equals one plus the clock’s final balance. Settled homes hold at most one. The clock must therefore leave E empty. Its first unit would have stayed, so no grant or clock payment could have reached E.
2. Every sender in the flight uses a cyclic list of three distinct doors. The respective issue counts are 5 at N, 4 at K, 2 at B and 32674317, and 1 at each of I, Z, 32674307 and 32674318. None is divisible by three. At each sender the clock must make a whole number of turns. Otherwise both solo lists have an incomplete final turn. Each such turn pays the first door. Their combined lengths modulo complete turns are two, three or four payments. A single list of any of these lengths cannot give the sum of the two partial lists. For lengths two or three it pays the first door once. For length four it pays the third door once, while two length-two lists omit it.
3. Walk backwards along the measured flight. If a clock turn occurred at the last sender, it would have paid E. Thus there were no clock issues there. That sender opened with a resident, so it cannot have accepted any additional grant or clock payment and settled without issuing. Apply the same reasoning at every preceding step.

The clock’s payments have no endpoint on the flight. No chain of post-release signed contacts dates an independent clock mark inside this flight under the count condition. The argument covers all clock allocations in these collars under the specified opening. The [gated clock](README.md) uses additional operations. An instrument that changes the counts can also provide a time comparison, as N’s two extra calls illustrate.

## Which intervals does this predict?

Assume a common flight duration $f>0$ and a prompt reply after $h>0$ on every intake, with no extra waiting. Set $D=f+h$. Successive receipt gaps at N in the joint run are then **2D, 2D, 2D and 8D**. The first three returns follow one call each. The last needs the eight transfers above. In particular the two replies from B each advance N by one receipt from its preceding K reply. The second of those intervals takes four times as long on this assumption.

The reader constructs the full comparison with $f=h=1$. It also inserts a wait of four units at X, retaining every payment word and changing the ratio to five. These are two assignments to the recorded orders. The observer books fix the order and leave the extra wait open. An independent timing of the two K-to-B intervals would distinguish the assignments. OW-03 requires an undriven phase recurrence at a frequency predicted by the measured rest energy. The two remote exchanges give a causal timing test and leave that premise open.

Run `python3 -IBS minimal_clock.py` here for the signed records and finite checks. With the model dependencies, `python3 -IB minimal_clock.py --native` repeats all three preparations on the eight panels and compares the full post-release payment words.
