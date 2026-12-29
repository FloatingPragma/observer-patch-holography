# Two opposite regional signs at the same crossing

On one prepared Level 202 guide, 33363969 pays 33360896 through its door 0 for the first time. Both ends record that payment in each of two releases. Within one contact of the moving work, observers can measure **+⅓ on one release and −⅓ on the other**. At each end of this common crossing both source stations lie outside the one-contact neighbourhood. The measured signed amount transferred across the bond is **−⅓ in both cases**. Independent copies give the same result when all twelve stations are priced after each payment. [Preparation and selection](PLAN.md) · [Paid books](books.json.gz) · [Work calibration](../METER.md)

### What the two stations can compare

Keep the same six ready doors, one resident per ring site and six empty exterior catchers. Release one unmarked surplus from 32670721 (positive) or 32676864 (negative). No further grant enters during the flight. Station 33360896 has received no earlier payment on the positive exposure. On the negative exposure it has already received from 32674305 and paid 33363969. Below, A denotes 33363969 and B denotes 33360896. Gains use the original eighteen paid tasks and each setting's dark comparison.

| Launch | A and B before A pays B | A and B after A pays B | B's receiving credit | B's next actual payee |
|---|---|---|---:|---|
| Positive | +⅓, 0 | +⅔, −⅓ | 1 | A |
| Negative | +⅓, −⅔ | +⅔, −1 | 2 | 32674305 |
| Positive, advance only B's initial door | +⅓, 0 | +⅔, −⅓ | 1 | 32674305 |

The only extra immediately spendable unit moves from A to B in all three exposures. All other stations have zero signed change at both cuts. The receiver's earlier outgoing payment leaves the negative preparation a difference of −⅔ at B before the common arrival. In both arms B's receipt changes its own inventory by −⅓. B's next payee can be read on a matched copy **before** that arrival, by funding exactly one task at B. The positive control changes the next payee while preserving the two-station signed reading across the contact. With the common opening both free flights ultimately pay catcher 33363974; advancing B's door sends the positive surplus to 33360903. Direct one-unit deposits at either catcher give a local price saving without the shared crossing. These comparisons distinguish a signed regional preparation from a charge-dependent deflection at B. [Independent reader](read.py) · [Two-collar reacquisition](acquire.py)

**What can follow a common path?** A payment from u to v decreases this inventory at u by the calibrated gain of v and increases it at v by the same amount. Two preparations making the same sequence of directed payments therefore keep their difference at precisely the same stations for the duration of that shared sequence. If both signed distributions fit within a given distance of the traveller throughout, their difference must be supported in the intersection of all those neighbourhoods. This statement concerns the fixed additive meter. In the 4,374 archived six-source single launches, 936 comparisons of an opposite-source pair on the same opening have a common directed payment with both entire signed distributions within one working contact of the traveller at both ends. Four also exclude both sources from both neighbourhoods. No pair shares two consecutive directed payments under the one-contact condition. These are counts of paired positions on the finite menu, including repeated visits. [Archive and physical-distance enumeration](reach.py)

### Which work ratio could weigh these releases?

Three calibrated work scores gave the following results. The positive and negative task groups each count savings on nine of the eighteen real tasks. Unsigned work counts them all. The two returns in the first two columns use the [original return guide](../README.md). Its first three stations carry the whole reading A on one return and its other three stations carry B on the other. Here A and B denote gains, not station names.

| Work meter | Positive return | Negative return | Common payment, amount left at sender on positive release | Amount arriving |
|---|---:|---:|---:|---:|
| All tasks | 1 | 1 | 0 | 1 |
| Positive tasks | ⅔ | ⅓ | ⅓ | ⅓ |
| Negative tasks | ⅓ | ⅔ | −⅓ | ⅔ |

Every score travels in full through both original returns. At the new crossing the sender retains A−B. Requiring the same score to accompany the whole unit through this additional payment forces A=B. The enrolled harmonic relation then gives that same value at *all six* exits. This holds for arbitrary fixed real linear task gains on this calibration. Thus the apparent return ratios 2 and ½ belong to two distinct measured work responses. The held contact identifies the cause of their disagreement. Requiring carriage across this contact selects a ratio of one for a nonzero transported work score. None of these observations calibrates a particle's inertia. [Price and transfer check](mass.py)

To weigh two species, one route is to measure translational energy gained over the same independently established change of coasting speed for each. The common relativistic factor cancels, leaving the rest-mass ratio independent of the absolute energy unit. A contact count times an assumed duration does not supply those speeds. The two signed preparations also require an independent species identification. [Matched-speed mass test and existing reversal control](../../../inertial_work/README.md)

Run `python3 -IBS read.py`, `python3 -IBS mass.py` and `python3 -IBS reach.py` for the archive checks, and `python3 -IB acquire.py` with the native dependencies to reproduce the seven exposures on physical collars three and six.
