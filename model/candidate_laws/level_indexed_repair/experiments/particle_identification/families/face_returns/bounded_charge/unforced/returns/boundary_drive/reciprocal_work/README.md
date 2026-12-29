# Reverse the drive and weigh the same moving unit

Observers **3046 and 2875** record seven net payments in one direction or seven in the other under two different funding choices. At a larger, held dose they record **+29 and −29**. Does the natural work unit crossing their bond produce a proportional response back at the source? The extra source work is zero for both weak settings. It becomes one payment on just the positive strong setting. The two bond calibrations and the work of the individual unit can therefore be tested separately. [Natural flight and three signed returns](../../README.md) · [Earlier boundary calibration](../README.md)

## Interchanging source and receiver

**2a · Observer measurement.** The two working bonds are E, **3225→3048**, and F, **3046→2875**. On the original seed-1480 bounded Level 202 flight, the sole surplus traverses each, with matching payer and payee records. At 3048’s receipt 769, and again at 771 after its three signed marks appear, retain the original surplus. Give N extra units to one end of E on one copy, or the same N to the other end on a matching copy. Allow ordinary service to finish. Both ends of F count forward payments minus returns. Subtract the two preparations’ readings. Repeat the whole experiment with E and F interchanged. The resulting contrasts at *each* natural gate are:

| N at the selected source end | Source E, measured at F | Source F, measured at E |
|---:|---:|---:|
| 1 | 1 − 1 = **0** | 0 − 0 = **0** |
| 128 | 20 − 6 = **14** | 20 − 6 = **14** |
| 512 | 81 − 23 = **58** | 83 − 25 = **58** |

Every counted unit was paid on a working bond with a receiving observer. The N=512 rows are held beyond the N=128 measurements. Both give the same answer under interchange even though their component counts differ. The native theorem below predicts a common large-dose coefficient and finite intervals around it. Exact equality of the two rounded counts at these three doses is a measured result. [Bilateral books](books.json.gz)

## An independently reversed current at the target

**2a, 2b · Named observers and matched events.** Enrol the same unit just before its 3046→2875 payment, on 3046’s receipt **808**, and just after, on 2875’s receipt **846**. For the reference remove that single surplus externally to the inactive collector on a disposable copy; keep the existing door settings, resident holdings and prefix. In the science arm leave it freely payable. The other 6,425 working sites and all funding choices match. Give N units to 2388 and N to one selected end of E in each arm. The common 2388 bias was chosen from the chart to reverse the target current. Once the grants are in, the drive and science work clear through the ordinary service. Read the **target bond F on the reference** and the **marginal signed source work at E** by subtracting its reference count from its science count. Credits label the gates. Counts are integrated over complete clearance.

| Source choice and dose per payer | Paid target current, unit parked | Paid source current, unit parked | Extra paid source work when unit retained |
|---|---:|---:|---:|
| 2388 and 3225, 128 each | +7 | +41 | 0 |
| 2388 and 3048, 128 each | −7 | −44 | 0 |
| 2388 and 3225, 512 each | +29 | +163 | +1 |
| 2388 and 3048, 512 each | −29 | −177 | 0 |

This entire table holds at both ends of the unit’s actual step. On the retained arms all later directed counts from the earlier gate agree with those from the later gate once the original 3046→2875 issue is removed. The [reader](read.py) checks this on every door. The response at E compares signed transfers between its two working observers. Other contacts and collection enter the complete account. [Reversed-drive books](biased.json.gz)

Suppose this source-work reading were a fixed real charge times the measured applied target current, allowing an unknown offset at each strength common to its two polarities. Subtracting the polarities requires both **14q = 0** and **58q = 1**. Even the best constant q misses at least **7/36 of a payment** on one of these two contrasts. The minimum occurs at q = 1/72. A one-grant threshold could conceal a finer continuous response. This result excludes the exact scalar interpretation of these signed work readings. It also shows why the weak setting alone would misidentify the moving unit as neutral on this test.

A delayed control locates the extra source work. Let the original unit pay its final **988 contacts** to collection before either drive receives a single grant. Apply the equal 128-per-payer pulse four times. The excess work at E is **0, 0, +1, 0** on the 3225 drive and **0, 0, +1, −1** on the 3048 drive. The polarity contrast first appears on pulse four, entirely after the original unit has left. The changed guide suffices to reproduce the full strong-field reading. The same scheduling theorem holds for any function of final directed payment totals and holdings at fixed funding. Establishing a force on the travelling unit calls for a discriminating reading while it is still present. [Four delayed pulses and their controls](after_collection/README.md)

## Why the large-dose response is reciprocal

Let A be three times the identity minus the adjacency of the working chart, grounded at the collecting doors. For an oriented receiver bond F=(a,b), solve Ap = δₐ−δᵦ. For a source bond E=(i,j), the common transfer coefficient is K=pᵢ−pⱼ. A is symmetric and every working site reaches the boundary, so interchanging E and F gives the same K.

Here is the connection to bills the observers can actually pay. At site u, write each door count as Tᵤ+εᵤₖ, where 3Tᵤ is its total debits. For a run restoring the resident at each site, local conservation gives AT equal to the deposited or initially surplus stock plus the incoming ε. Therefore the signed receiver current equals the sum of the input units weighted by p, plus the sum of εᵤₖ times wᵤₖ. The latter weight is p at the destination (zero at collection), plus one on a→b and minus one on b→a. For a difference of two source settings the common initial surplus cancels.

Each home uses its three doors cyclically. A whole turn contributes zero after subtracting the mean of the three w values. Two exposures with the same starting doors differ by a contiguous segment of that cycle at each home. Its residual is zero, one centred weight, or the negative of one centred weight. Hence the error on the **difference** is at most the sum over homes of their largest absolute centred weight, independently of starting doors. An identical bound holds for a single exposure. The [checked integer barriers](certificate.py) enclose K in **(0.1133310436, 0.1133310496)** and bound the differences’ errors by **4.323 tickets at F and 4.624 at E**. Thus N≥41 forces a positive contrast at both receivers, although a single grant on the measured gates gave zero. The same barriers certify opposite signs for both biased drives even at 128 per payer. They use the operator and door cycles independently of the observed currents.

**OW-01, OW-12 and OW-20.** The ordinary rule forces transfer reciprocity on this grounded chart for the measured work currents. The chosen boundary, funding support and definition of source work specify the apparatus. Its common coefficient gives a collective transport gain. Assigning that gain to an individual electric charge would predict the wrong result in the held reversal. Identifying an independent coupling to a sharp product charge, constituent readings and physically ranged Coulomb work remains open.

Run `python3 -IBS read.py` for all recorded accounts. In the law’s environment, run `python -IB certificate.py`, `python -IB acquire.py` and `python -IB acquire.py --biased` for the independent bounds and native reacquisitions.
