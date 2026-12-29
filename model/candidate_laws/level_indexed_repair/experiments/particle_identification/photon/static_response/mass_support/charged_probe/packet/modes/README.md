# A signed work reading follows the same deposit through either exit

**Observers followed one localized unit and its entire signed reading through two successive transfers, including either choice of downstream exit.** On a second mounting the same detector followed a deposit with the opposite sign. One extra hit at the first receiver produced two separate deposits with identical signed readings. All these signs are calibrated against measured terminal payments. Their electrical interpretation and the momentum of either deposit remain open. [Prepaid source and impact books](../README.md) · [Separate terminal calibration](../../../../README.md)

### 2a and 2b · What are the observers following?

Use the six ring stations, six forwarding neighbours and twelve farther catchers. A detector adds the final receipts at those catchers with specified signed gains. For each ring source, 770 single-grant exposures restore all the ready doors. The average terminal score per grant is its stock coefficient $q_u$. Each forwarder's coefficient is the average of its three payees' coefficients. The ready-door contribution changes by $q_u-q_v$ each time $u$ pays $v$. On the twelve workers these changes sum to zero around a full turn. This extends the terminal meter to any intermediate cut of the same apparatus. A payment moves exactly $q_v$ from the sender's reading to the recipient's reading. Separate work bids and tests of the first payable door at all 24 stations give the local readings independently of summing that payment. Every comparison subtracts the same-field, equally funded bypass preparation.

On the mounting with launcher 32676864, the successive working receivers are A = 32670721 and X = 33358336. X can pay Y = 33363969 or its own exterior neighbour. First use the [two previously measured sine profiles](../../../mixed_response/README.md) as signed gains on the terminal pairs. Both readings arrive at X with the work. The first, +2/5, travels whole from A to X to Y and, on the unpulsed guide, returns whole to X. On the same X-to-Y transfer, the second reading splits into +4/11 at X and −2/11 at Y. The independently calibrated ternary reading stays entirely at X. Sending the work through the exterior exit instead splits both sine readings. The first sine profile alone can follow the Y arm. For a combination of the two profiles to follow the Y arm, its second coefficient must vanish if its first is arbitrary. The remaining first profile splits on the exterior arm. Thus neither profile nor any nonzero combination follows both free choices. [Exact readings on both poles and both sine profiles](read.py)

### A detector that covers both exits

For an entire reading $c$ at X to follow one payment, the recipient must have $q_v=c$. To follow either exit the condition is $q_Y=q_X=q_{\mathrm{exterior}(X)}$. We used this requirement to design the terminal detector. Its coefficients were selected for this purpose. The source calibrations, intermediate charge distributions and two-impact results can all be checked against separate books.

Allow each terminal catcher to count its receipt as −1, 0 or +1. The exact scan over $3^{12}=531{,}441$ meters gives 130 with a nonzero gain that can follow both exits. Every one has a uniform stock gain across all twelve working stations. Allowing individual integer gains up to magnitude two first permits opposite signed stocks on this guide while covering both exits. In ring order, give the two catchers on each branch gains $(0,1),(0,1),(2,2),(-2,-2),(-2,-2),(2,2)$. Their actual calibration totals from the six sources, each over 770 launches, are $+385,+385,+385,-385,-385,+385$.

This detector reads **+1/2**, located with the unit of available work at A, then X, then the selected payee of X. Both physically different exits give the whole +1/2 at their first receipt of this payment. On the translated preparation with launcher 33358336 the same bank measures **−1/2** carried to receiver 33360896 and then to 32674305. These two preparations distinguish signs of an observable with the same one-unit work price.

### One known impact at X

| Preparation after the +1/2 reaches X | Immediately spendable work at X | Location of the entire signed change after X pays |
| --- | ---: | --- |
| No hit | 1 | +1/2 at Y |
| Y pays one to X | 2 | +1/2 at Y and +1/2 at X's exterior neighbour |
| Exterior neighbour pays one to X | 2 | Same two +1/2 readings |
| One local grant at X | 2 | Same two +1/2 readings |

Both incident payments and both ensuing jobs have independent payer and payee tickets. In the two-impact comparison the data fix both outgoing signed readings. These charge and work meters give the same history after either assignment of the original unit to the two outgoing deposits. During free transport, a local replacement grant at X gives the same later unmarked work records as the prepaid launch. Thus this detector can follow signed work across a turn. A species identification requires an additional reading that selects its physical electrical coupling and independently measures motion or inertia on the same preparation.

There is a precise limit to improving this measurement by choosing more counter weights. In every additive meter with the same stock and ready-door rule, a one-unit payment entering an unchanged recipient moves exactly its coefficient $q_v$ there. If two preparations each carry their entire point-localized sign through the same receiver, both must give $q_v$. Observing opposite signs at different sites therefore establishes a movable signed work reading. A same-port comparison of two distinct electric charges would need a further physical distinction. [Finite transport theorem](PaidTransport.lean) · [Native charge classification](../../../../../../charge/CLASSIFICATION.md)

Run `python3 -IBS read.py` and `python3 -IBS banks.py` for the two comparisons. The [source acquisitions](../acquire.py) reproduce the local bid and impact records on two physical Level 202 collars. [Counter search and impact replay](banks.py)
