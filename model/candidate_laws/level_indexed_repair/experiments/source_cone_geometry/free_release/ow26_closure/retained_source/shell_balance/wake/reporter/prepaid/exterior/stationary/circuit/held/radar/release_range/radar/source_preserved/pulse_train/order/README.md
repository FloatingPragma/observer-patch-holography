# The same two clock windows reverse their order

Let \(H_i\) be the caller …788046’s \(i\)th receipt and \(T_j\) the reflector …788043’s \(j\)th receipt. The first two pulses admitted on reply preserve the independent B and C work bids. Neither site participates. Match all signed issues and arrivals, including side payments. Across both widths the **same three consecutive intervals on each clock** obey these causal orders:

| Preparation | Order deduced from the two local histories and the connecting tickets |
|---|---|
| C formed through its donor | \(H_1\prec T_2\prec T_5\prec H_4\) |
| C vacant | \(T_2\prec H_1\prec H_4\prec T_5\) |
| One grant placed directly at C | Same as vacant |

On any dating strictly increasing along this order, the reflector’s mean interval from receipts 2 through 5 is **shorter** than the caller’s mean interval from 1 through 4 on C3 and **longer** on the controls. The result permits varying receipt periods, arbitrary positive waits and different time origins. Enumerating all 100 pairs of nonempty windows in the first five receipts on each clock gives just this reversed containment. Its sign is sharp. Set the caller’s two outer dates to 0 and 1. For any \(0<\epsilon<1/2\), reflector dates \(\epsilon,1-\epsilon\) on C3 and \(-\epsilon,1+\epsilon\) on the controls have the required order and extend to all other entries. The change in the ratio of mean intervals has no lower multiplicative bound greater than one.

### If each observer assigns a constant period

Put \(H_i=i\) and \(T_j=o+qj\) in the caller’s units. Only the relative period \(q>0\) and offset \(o\) are being tested. In the untouched two pulses the exact order-only intervals are **\(1/2<q<1\)** on C3 and **\(1<q<3/2\)** on both controls. For the other bounds, the order includes \(T_2\prec H_2\prec H_3\prec T_4\) on C3 and \(T_2\prec H_1\prec H_2\prec T_3\), \(H_2\prec T_3\prec T_5\prec H_5\) on the blank. Each interval is necessary and sufficient when only these two clocks receive fixed periods. For example, \((q,o)=(3/4,1/8)\) on C3 and \((5/4,-13/8)\) on the blank date both clocks consistently.

For the clearance-admitted programme the undisturbed prefix contains zero volleys on C3 and one on the two controls. The one-volley order on the controls requires \(q>1\). On each preparation, the first impossible constant-period prefix is three volleys when admitting on reply and two when admitting on clearance. Each half of the 48-volley train is individually infeasible on both modes and both widths. The complete reply-admitted train gives both a containment requiring \(q>3/2\) and another requiring \(q<1/2\). Clearance admission gives \(q>2\) and \(q<1/3\). Without constant periods, those same enclosures imply that the product of the longest-to-shortest receipt interval ratios at the two clocks exceeds 3 and 6, respectively. These long windows include contact with the source sites.

### How the test handles timing assumptions

The [order reader](read.py) retains the order of every local journal, pairs every working issue to its receipt and joins successive volleys on the same local books. An issue to a drain remains a local event. The last opposite-clock receipt in the causal past of each receipt gives every necessary cross-clock inequality. Each \(H_i\prec T_j\) yields \(o>i-qj\) and each \(T_l\prec H_k\) yields \(o<k-ql\). Comparing all lower bounds with all upper bounds eliminates \(o\). Any feasible dating of the fixed endpoints extends to the whole finite order by placing the other endpoints between their dated predecessors and successors. The reader constructs and checks rational extensions. No elapsed time is assigned to the boundary between two volleys.

The [joint timing check](prefix.py) also imposes one constant positive time in each direction on the caller–reflector contact. With the [parent study’s bracketed direct issues](../README.md), the untouched C3 range is still \((1/2,1)\). Applying the same requirement to every direct ticket, including startup issues, narrows it to \((2/3,1)\). One full dating has \(q=5/6\), offset \(-5/24\), outward time \(1/12\) and return time \(1/48\). Neither control admits even the bracketed constant-transit model. The checker eliminates the three nuisance parameters by exact linear inequalities and verifies complete positive-gap witnesses.

**When a clock can timestamp two entries together.** A matched payment may instead be treated as one instantaneous event. With strictly increasing dates for distinct local entries, the displayed nesting stays strict because its bounding receipts belong to distinct payments linked by local order. If payments can be instantaneous *and* a subsequent issue can tie a receipt, a weaker conclusion follows. Requiring only positive gaps between successive receipts at every station, the joint checker explicitly realizes \(q=1,o=-1\) on all three undisturbed prefixes. The record order still reverses; equal elapsed endpoints can give equal mean periods. The strict interpretation needs temporal separation of the bounding events.

For OW-27 this measures a change in how the caller’s and reflector’s clocks fit between each other’s records. The two preparations with an occupied C still differ. A conversion of these ticks to proper time and a prediction for freely propagating light around an independently weighed source remain open.

Run `python3 -ISB read.py` and `python3 -ISB prefix.py` on the [original signed books](../books.json.gz).

A retrospective [single-echo check](single_echo.py) tests the 276 earlier programmes on both collars. Among 120 C3/vacant pairs with the same returned ticket route, retained bids and silent B and C, only 12 pairs of nonempty caller/reflector windows share their receipt indices across arms; ten have equal lengths in ticks. None reverses containment, even allowing ties. Including the archived formation receipts gives 35 window pairs and still no reversal. The first two continuing volleys supply additional clock records.
