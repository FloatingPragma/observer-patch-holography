# Does the source change what the probe can make a neighbour do?

With the source and probe held at the same two stations, changing the prior loading reverses the sign of the interaction at one receiver. Pooling probe tickets also recovers a signed additive inventory with the source interval sealed. [Matched receiver comparison](fixed_sites/README.md) · [Blind inventory](fixed_sites/blind_meter/SIGNED.md)

Observer 7 recorded **678 payments from 2** when the source was at 22 and **498** when it was at 28. Both numbers were predicted in advance. They held when a separately funded probe had either measured sign, and when it was absent. The source therefore accounted for the entire 180-payment difference at this detector. A second receiver detected an interaction between source and probe. On opening 1901, observer 11 received one payment from 0 with the probe alone. With the source already present, adding that probe brought **zero additional payments** from 0. This one-payment deficit occurred with all four combinations of source and probe sign. [Plan](PLAN.md) · [All readings and local clocks](readings.json)

## 2a · An independently measured source and probe

Use fresh copies of each complete 38-station Level 0 opening. Admit 2,161 units at either 22 or 28 and one at either 26 or 30 before unrestricted service resumes. The controls admit the source alone, the probe alone, a blank, a 2,160-unit grant or just the one- and two-unit remainders. Each credit counts a payment arriving at that observer. Each addressed receipt identifies its payer by the incoming door. At opening 1901 receiver 7 starts at credit 91 and closes at 1,612 or 1,369 in the joint exposures. Receiver 11 starts at 97 and closes at 1,741 in all four. [1879 journals](books-1879.json.gz) · [1901 journals](books-1901.json.gz)

The sign assay uses the contact roster of these same openings. Let $q(u)$ weight one unit of stock. Let the change in ready-door offset on paying $u\to v$ be $q(u)-q(v)$ modulo three. Going once around the three doors returns to the starting offset exactly when the three neighbouring weights sum to zero modulo three. Ground the collector and solve these equations at every working station. There are eight independent weights. Every solution obeys $q(22)=-q(28)$ and $q(26)=-q(30)$. The source and probe pairs have **independent orientations**. We choose 28 and 30 as the two +1 references and set the other six free coordinates to zero.

All working holdings return to their opening values at clearance, as the issue and receipt balances verify. The change in the pooled ready-door offsets therefore measures the admitted inventory. We compute it from the issued-door sequences without using the donor name in the sum. The source-only shots give −1 at 22 and +1 at 28. The probe-only shots give −1 at 26 and +1 at 30. The four joint readings equal the corresponding sums modulo three.

### Predicting the addressed work

In the [earlier reciprocal calibration](../README.md), a grant of 6,480 units at 2 produced 2,031 issues on each door at 22 and 1,491 at 28. The reciprocal full-turn response predicts $2031/3=677$ and $1491/3=497$ issues on each door at 2 for grants of 2,160 at those two sources. The original 162-unit calibration at 0 gives 520 on either source for receiver 11's counted door. The 2,160-unit controls verify that every station completes full turns and restores its ready door. Each station also restores its holding.

The remaining source unit and the optional probe unit can therefore be traced from the calibrated opening doors, with each transfer advancing one door. This predicts one additional payment from 2 to 7 for either source and either probe. Counting the full turns first is a legal way to clear the joint grants. The receiver's total is invariant under the clearing order for deterministic cyclic doors. One way to see this is to compare any legal sequence with a clearing sequence from the same funded opening. If one station were first to exceed its count in the latter, the other stations would have sent it at most as much as in that cleared copy. It would have no surplus available for that extra issue. Applying the bound both ways gives equal issue counts at every station. The number of uses of each door follows from its initial direction. The native acquisitions use unrestricted service. Every working contact confirms the predicted total from the two small units plus the full-turn control. [Cold reader and finite calculation](verify.py)

## 2b · Which part survives subtracting the source and probe alone?

For each addressed receipt count $W$, the interaction is $W(s,p)-W(s,0)-W(0,p)+W(0,0)$. It measures how much the source changes the **additional** work caused by inserting the probe. A negative value records a shortfall against the two separate preparations. The following comparison covers all 108 directed working contacts. Each payment has matching ticket words at its two observers.

| Measurement | Opening 1879 | Opening 1901 |
| --- | ---: | ---: |
| Interaction at 7 from 2, all four combinations | 0 | 0 |
| Interaction at 11 from 0, all four combinations | 0 | −1 |
| Doors where reversing the probe changes the interaction, source at 22 | 24 of 108 | 0 of 108 |
| Doors where reversing the probe changes the interaction, source at 28 | 12 of 108 | 0 of 108 |

Opening 1879 shows that the readout could distinguish the preparations. For instance, 18's receipts from 17 have interaction −1 for the pair 22 and 26 and zero for the other three pairs. On opening 1901 the two probe preparations give identical interactions on every working door for each fixed source. This result concerns the integrated addressed counts. Individual words, their ordering and other detectors can distinguish more.

**OW-01 and OW-20.** These receipts connect a finite signed inventory and a calibrated local work test on the same law and openings. The 180-payment contrast follows from the measured routing response. The one-payment deficit depends on the opening and survives probe reversal on 1901. Source and probe identities here are funded preparations at different stations, and the relative sign orientation is supplied. Attraction, repulsion, work in physical energy units, calibrated separation and the strength of a Coulomb response remain open.

Run `python3 -IBS verify.py` here for the standard-library reader. Run `python3 -IB acquire.py` to reproduce all 34 native clearances with NumPy and a C compiler.
