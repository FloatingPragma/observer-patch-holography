# What forces the same value for two stored jobs?

**2a and 2b · OW-26 · bounded Level 202 opening 1477.** A detector at 1350 can store a job. So can 1852. Allow every worker to assign its own arbitrary value to each combination of holding and next door. Require each actual payment to conserve the sum and allow the collector any value function of its total stock. **All 265 tested jobs must then have that same value**, including the unit transferred in the [paired release](PAIRED_RELEASE.md). Allow collection to distinguish the payer and even 1350 and 1852 can disagree.

[Signed records](fourth_price.json.gz) · [Native acquisition](acquire_fourth_price.py) · [Independent reader](fourth_price.py) · [Original purchases](WORK_LOAD.md)

## Match one payment at a time

Use placement zero and the low purchase on the larger array. Match its old books through top-up, before the four probes. Every worker now has one unit. Supply a single extra unit to a chosen worker, clear and repeat. During each launch the payer goes from two to one. The recipient goes from one to two until the unit reaches collection. Each observer counts receipts on its own clock and orders the issues between them. Check both ends of every internal payment, including its mask, and advance the payer's next door cyclically. No duration per transfer enters.

A search using the doors chose launches for coverage. The native follow-up returned the following counts at each intake priority, reversing traversal with priority.

| Comparison | Count |
|---|---:|
| Isolated launches | 1,771 |
| Paid transfers | 556,291 |
| Workers that paid through all three doors | 6,426 |
| Workers receiving from one payer at all three positions of their own door | 6,268 |
| Further workers linked by two overlapping pairs of positions | 158 |

The laboratory supplies the initial holdings, grant schedule, clearance cuts and contact dictionary. The reader consumes the local reports along each single-surplus path. It checks the coverage directly without relying on the search.

## Why the prices coincide

Let $E_u(m,d)$ be a fixed local contribution at worker u, holding m, with next door d. Assume additivity across workers, conservation on each completed payment, and a collector contribution $C(n)$ depending only on its total n. These hypotheses leave all numbers in each worker's table free. Assume the tables transfer across the specified preparations. In particular, journal content, the experimental supports and the origin of a unit have no separate changing value in this account.

For a payment along door d from u to v when v has next door h, conservation gives

$$
E_u(2,d)-E_u(1,d+1)=E_v(2,h)-E_v(1,h).
$$

Doors wrap modulo three. Repeating the same paying door at two positions of the recipient equates those two increments. The last two rows of the table therefore force a single increment $w_v$ at each v, valid for all three positions. For collection the increment could still depend on the total already collected.

**Compare two orders.** Fork the same low preparation immediately after top-up and clearance, before any subsequent grants. Hold fixed the placement, priority, all books, holdings, next doors and reserved funding. Only the order of the 1,771 admitted grants changes. The native order is the one in the archive. On the counterfactual copy reverse that list, clearing each in turn. The [opening](../../../opening.py) starts collection at zero. The signed issues give zero payments to collection during the low purchase and 186 during top-up. Both orders therefore start at **186**. This second list of exits is a deduction from the measured next doors. A single surplus must follow the indicated door, advance it and continue until collection. The reader computes this list separately from the native acquisition. Require the same conservation law for both orders.

Each launch adds exactly one to collection. At launch $j=1,\ldots,1771$, both orders give $C(n+1)-C(n)$ with $n=186+j-1$. Connect the two final paying doors at each ordinal. A given door always spends the same amount because its payer goes from two to one through that door. The 1,771 comparisons join **all 430 collection doors into one connected component**. Their common decrement is some $e$. Thus set $w_v=e$ for collection. No linearity of C outside the tested range follows from the ordering argument.

Write $P_u(d)=E_u(1,d)$. Each paid door to v gives

$$
P_u(d+1)-P_u(d)=w_u-w_v.
$$

All doors were used. Sum around a turn to obtain $3w_u=\sum_{d=0}^2 w_{v(u,d)}$, counting repeated collection doors separately. Any maximum above e must propagate along every door, all the way to collection. The same argument applies to a minimum below e. The reader checks reachability from every worker. Thus $w_u=e$ everywhere and both $E_u(1,d)$ and $E_u(2,d)$ are independent of d.

## Test empty seats and the original sources

On a fresh blank with 265 empty loads, launch one unit at a time from already full neighbours. **266 launches made 872 transfers, filled every load and sent one unit to collection.** Every final payment into a vacancy has the same payer decrement e just proved. Before its first receipt the empty station has never paid. Thus at its opening door $d_u$,

$$
E_u(1,d_u)-E_u(0,d_u)=e .
$$

This includes 1350, 1852, both launchers 2136 and 1854, and the two outside meters 1354 and 720. No value at an untested empty door is needed.

For the five funded [load trials](WORK_LOAD.md), admit the same units one by one in increasing station order on fresh copies, clearing after each. All donors start each launch full. The reader verifies the original admissions by signed balance and compares every issue count, filled set and collection total between serial and batched purchases. All agree at both priorities. Order and carried messages may differ. The 190 distinct filled seats across these trials are a subset of the blank assay.

| Purchase | Admitted units | Sent to collection before top-up | Extra value retained before top-up |
|---|---:|---:|---:|
| 265 seats, north or internal move | 187 | 0 | $187e$ |
| 265 seats, low | 186 | 0 | $186e$ |
| 205 seats, north | 187 | 4 | $183e$ |
| 205 seats, internal move | 187 | 5 | $182e$ |

The last two purchases split the predictions of admission count and retained work. The stored contribution on each is determined by the terminal holdings, even though the batched run can visit untested higher holdings. At any fixed list of surveyed positions, its extra first moment equals e times the sum of positions of filled seats. An interior move leaving those seats unchanged gives zero change of that moment. This selects the **stored** column of the [aperture comparison](APERTURE.md) for this local account after clearance. It does not calibrate the contact chart as a physical ruler.

## Where the implication stops

**Change the collector.** Price a collection payment at 1 if its payer number is below 1500 and at 2 otherwise. Extend these values by the three-door averaging equation. The finite absorbing walk gives a solution since every worker can reach collection. Take $E_u(m,d)=m w_u+P_u(d)$ with the door differences above. The differences sum to zero around each turn, so these tables exist and conserve every payment, even at higher holdings. Starting all worker bounds at 1 and 2 and averaging with outward rounding in units of $10^{-8}$ for 780 passes gives **$w_{1350}<1.75<w_{1852}$**. This artificial control uses the very same reports. This collector retains more than a stock count. If its prices instead lie in a known interval, the same maximum argument confines every one-to-two increment to that interval.

**Weigh the housing.** The census establishes relative values in a class of conserved accounts. Even $e=0$ fits. Physical rest energy still needs an independently calibrated nonzero scale and evidence that the account includes all changing contributions. The [two listeners](HELD_RECOIL.md) could check inertia by recoil. In the paired release the extra return to 1854 changes no endpoint door value here. With localized energy at the surveyed stations, this removes the possible door correction to the endpoint moment. Motion of a housing mark, conservation of the physical centre of energy, other memory contributions and the response to gravity remain separate tests. A movement of entries through the books supplies no displacement of the apparatus.

Run **python3 -IBS fourth_price.py** for the signed replay. Run **python3 -IB acquire_fourth_price.py** in the law environment to reproduce the archive.
