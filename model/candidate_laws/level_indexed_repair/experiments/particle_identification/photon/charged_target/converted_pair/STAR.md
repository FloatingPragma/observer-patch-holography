# One observer resolves both signs left by a neutral flight

**One unmarked release at 1940 gives +1 and −1 on two separately calibrated six-valued readings.** Observer 32674317 reads each from its own sequence of receipts on a matched copy. The first sign appears when B pays T. The second appears when B pays D. Diverting the flight around T leaves only the negative reading in the two surveyed regions. A shuttered launch and a blank give zero on both. The science flight receives no further grants. [Native records](paired_star.json.gz) · [Independent reader](joint_star_read.py)

[Counting the exported payments](JOINED.md) gives a real-valued signed current. Four standards predict the previously withheld responses at D, M and W. This comparison locates the full negative deposit at D even after D pays N.

### What the receiver can distinguish (2a, 2b)

Select one of two sets of four workers for the readout. The first contains hub C = 32676887 and its three neighbours T, M, Z. The second contains hub N = 32676893 and its three neighbours Z, D, W. They share Z and use the same receiver P = 32674317 outside both. On separate copies prime each selected worker with one grant, let it pay to refusal, then fund a sequence of test grants on that set alone. After each test three separately funded pilot payments give exactly one closing receipt at P. A payment from Z before the close records a hit. The two controls at P are native, unmarked incoming words. [Protocol](STAR_PLAN.md) · [Native acquisition](paired_star.py)

| Paid event on the free 1940 flight | C region | N region |
| --- | ---: | ---: |
| Flight reaches B, before target contact | 0 | 0 |
| B pays T | +1 | 0 |
| T returns the payment to B | +1 | 0 |
| B pays D | +1 | −1 |
| D pays N and the flight stops | +1 | −1 |

Values are changes from the corresponding opening modulo six. Both optical circulations and both physical collars reproduce these records. Stopping the flight at an initially vacant D also gives (+1,−1). A single launch from B copies the two signs exactly. Bypassing T gives (0,−1), with the complementary positive ternary change at B, outside both sets. The detector recognizes the encounter even when the release point changes. [Launch and bypass controls](paired_star.py) · [Independent local ternary accounts](README.md)

### How P reads a calibrated sign

Assign weights (3,1,1,1) to (C,T,M,Z) and (3,1,−1,3) to (N,Z,D,W). In either aperture three times each weight is the sum of its three neighbours’ weights modulo six when the exterior is grounded. A worker's contribution is its weight times its locally priced holding, plus a ready-door offset. On paying a neighbour the offset increases by the payer’s weight minus the neighbour’s. The complete set preserves its total on every internal or outgoing payment. An external arrival adds the weight at its entry. At every site and door, reduction modulo three equals the earlier independently calibrated signed account. The four priming grants add zero modulo six.

P can recover this account using its receipts alone. On the C aperture each Z test gives one input. After 18 initial tests the next 18 hits or misses choose one of 36 words, each identifying exactly one of the six phases. On the N aperture that programme leaves some signs ambiguous. Instead repeat the four inputs Z,Z,D,W. After 18 initial blocks the next 18 blocks give one of 54 words, each identifying one phase. After warmup the first 35 N-aperture tests already determine the value on all 81 settings. A 34-test prefix can leave two values compatible. Both full words repeat in the next window of the same run. The finite checks cover all 81 settings of the four ready doors in each aperture. Direct one- and two-grant standards test all three entry weights at N. [C decoder](star_read.py) · [N decoder and standards](joint_star_read.py)

### Take both signs to the same station

On a separate relay preparation, a positive surplus and a deficit relative to a common reference reach C on its second receipt. The assisting transfers, both incoming tickets and the payout are priced. Repeating with the donors rotated gives each sign at the **same C** across all three placements. At capture, C holds 4, 3 or 2 units in the positive, reference and negative arms. Independent local prices and first doors locate the complete signed difference at C. P reads +1 or −1 relative to the corresponding reference at opening, capture and return. This connects the measured sign to transport on this funded apparatus. [Nine relay preparations and six optical controls](star.json.gz) · [Earlier transport experiment](../../../joint/target_sign/transport/README.md)

### What follows for the electron and photon?

At D’s first receipt, the negative six-valued difference is entirely at D. D can spend one unit there. After D pays N, D’s holding falls from two to one and N’s rises from zero to one. P still reads −1 on the N aperture. The local six-valued changes are now **+2 at D and 3 at N**. They sum to −1 modulo six. On the ternary meter D retains −1 and N gives zero. Thus even the combination of a conserved regional sign and a paid path leaves a precise choice of what the proposed electron reading tracks. The unassisted optical pair also [cannot completely erase its ternary changes](ANNIHILATION.md) after D’s first receipt on this charge profile.

The funded Z output and the transported deficit make a further distinction. Two deposits at Z give +2 on the six-valued meter. They agree modulo three with a single −1 deficit and separate by three on the new meter. One grant at ternary-neutral W also gives three. A grant at D plus a grant at W gives the same six-valued change as two grants at Z. P’s full hit patterns still distinguish those preparations. If independent electric calibration assigns W zero, **any additive electric reading obtained solely from this six-valued account must identify +2 and −1**, because it must ignore their difference of three. This leaves an independent electric action on the tracked excitation as a decisive measurement.

This identifies an observer-measured pair response on the reference law. Its electric unit, spin and inertial mass remain unresolved. The free incident pulse reproducibly generates the response. Coupling that pulse to the transverse electromagnetic field and measuring the energy of the same transferred quantum would establish additional premises of photon identification. A charged-lepton mass spectrum requires rest-energy comparisons on independently identified charged tracks. [Joint particle test](../../../joint/README.md) · [Mass-ratio tests](../recoil_spectrum/README.md)
