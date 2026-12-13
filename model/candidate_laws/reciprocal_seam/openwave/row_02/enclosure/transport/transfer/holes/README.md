# Can identical neutral rings weigh an added lower and a missing lower equally?

**The two electric costs agree. The two contact costs differ, even for identical starting rings.** A single lower leaves 664 and arrives at a vacant 647. The receiver gains one load and the donor loses one. The electric readings alone also accept a transfer of zero loads or two.

[Exact readings](readings.json) · [Replay](measure.py) · [Independent checks](test_holes.py) · [Earlier all-single comparison](../../../../ring_reference/README.md)

## Prepare one common reference

Use Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. The [contact receipt](../../../../light_balance/support/receipts.json) authenticates the wiring and the original lower at 664, upper at 688. The second opening, inventories, shutters, gradient with c5 fluctuations, bookings and detectors are supplied on replicas. These are calculated probabilities and means.

| Ring | Hub | Opening | Colour 1 | Colour 2 | Colour 3 | Empty target | Parking seat off target |
|---|---:|---:|---:|---:|---:|---:|---:|
| Donor | 688 | 664 | 667 | 666 | 689 | 691 | 690 |
| Receiver | 644 | 968 | 971 | 969 | 646 | 647 | 645 |

Join the hubs. Include each target's link to its parking seat, leaving 690–645 closed. Put a double at each opening, the three colours as shown and vacancies elsewhere. Keep the two ordinary repairs with zero current. Each leaves a lower at the opening and a neutral upper at the hub. The two signed collar coins each give amplitude −½ for this outcome, so joint acceptance is ¼. Each ring is neutral. The observers use these same preparations as the reference before delivery.

On separate copies keep each hub upper (U) or leave it vacant (V) by moving its upper through the empty target to the parking seat. Both exchanges write zero electric current and the target stays vacant. Total inventory stays fixed. Within each setting compare copies before and after delivery. Exchange 664–688, 688–644, 644–647, 688–644 and 664–688 in order with propagation parked. The signed writes at the first named ends are +3, +3, +3, 0, 0 in thirds. Both hubs recover their original labels. Reversing the bookings immediately restores every stock and field reading.

## What the receivers can distinguish

At delivery 688 reads +3 towards 644 and 644 reads −3 towards 688. The donor has a positive hole relative to its occupied reference. The negative ring has one additional lower at the previously vacant seat. Further ordinary material contacts are quiet. The following controls have **identical electric traces**.

* Start with uppers at both targets and keep the hubs upper. Delivery exchanges weak labels with no change in the load of either ring.
* Withhold the donor opening and park the receiver upper. Keep the receiver's no-current branch, probability ½. Transfer the double while other services wait. Two loads change rings. An ordinary comparison against the vacant hub opens that double at 664 before delivery or at 647 afterwards, turning it into two singles. Either contact stays quiet with the lower. The readers use separate copies so a test opening never precedes the delivery.

At the hubs towards their openings the first three means from arrival are (−2, −5/3, −11/9) and (1, 4/3, 16/9). At one declared face step per local record, the stationary component of a triple p,q,t is (3p−4q+3t)/2. This gives −3/2 and +3/2 against +1 before delivery. The [ring identity](../../../../ring_reference/README.md#infer-the-interior-term) gives 19/72 against 2/9 on each ring. Thus each gains **1/24**. The bridge gains ¼ and the two circulations carry an additional mean 1/12. These are [c4 field units](../../../../../../SPEC.md#declared-construction), with the common vacuum contribution subtracted.

## Does that equality extend to the material comparison?

On fresh copies measure the [contact observable](../../../../../row_08/NATIVE_CHANNEL.md#what-survives-a-charge-coincidence) on each link. It counts eight times the squared load difference plus the probability of odd dressed exchange parity. A sharp pair of different labels has odd probability ½. Equal labels give zero. Sum the means over the six links of each ring. The last column also counts the bridge and both parking links. Every entry is a change upon delivery in contact units.

| Donor, receiver hubs | Donor | Receiver | Two rings | All 15 links |
|---|---:|---:|---:|---:|
| U, U | +16 | −16 | 0 | +17/2 |
| U, V | +16 | +½ | +33/2 | +17/2 |
| V, U | −½ | −16 | −33/2 | −8 |
| V, V | −½ | +½ | 0 | −8 |

With upper hubs the donor's two adjacent load contrasts rise from zero to one. Both parity probabilities stay at ½. The receiver loses two contrasts. With vacant hubs one contrast replaces another and an equal pair of vacancies changes the parity count. Moving a **neutral** spectator therefore changes even the joint reading, including when every retained contact is counted. These are measurements of a separately commissioned contact operator. Its units and its contribution to physical energy during an ordinary wait require calibration.

The [equal-split implication](../../../../energy_exchange/ChamberLoading.lean) needs equal full addition and removal energies against an identified physical reference. Even granting a common conversion of electric and contact readings, an extra price k per load shifts the donor change by −k and the receiver change by +k. Equalizing the two interiors in contact units would require k = 16 with upper hubs and k = −½ with vacant hubs. No single such price restores equality on both. Subtracting the support costs instead leaves the equal electric terms and the [unmeasured price per conserved load](../../../../native_mass_identifiability/README.md). The test supplies neither an independently identified vacuum nor a one-electron rest energy.

From RER with the mounted archive and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.holes
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_holes"
~~~

The tests alone use deposited receipts.
