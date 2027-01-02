# Two observers outside can locate both stored jobs

**2a and 2b · OW-26 and OW-27.** Two stations can each receive one extra unit in private. Neither pays immediately. Two observers outside can tell which jobs are available using three further units. Two units cannot always do it. This measures spendable work independently of a pull.

[Signed books](outside_work.json.gz) · [Acquisition](acquire_third_grant.py) · [Independent check](third_grant.py) · [What would count as inertia?](HELD_RECOIL.md)

## The comparison

Use the bounded [Level 202 opening 1477, placement zero, 265 empty loads](WORK_LOAD.md), the reduced purchase of 186 and first clearance **before** topping up. In the [contact chart](contact_chart.py) about 1338 take three closed disks of radius 13 centred at 1338, 1116 and 1580. Each contains 406 workers. Of 6,426 workers, 5,950 are outside their union. Exactly two stations in the common intersection are empty, 1350 and 1852. The laboratory supplies fresh copies, the four possible private purchases at those stations, matched interventions and clearance. It withholds the purchase list. On separate copies, one more unit at the chosen station makes it pay immediately exactly when privately funded. The payees are 1471 and 1719 respectively.

Give one unit at 2136 twice, then one at 3647, clearing after each. Use only the incoming books at 1354 and 720. Each counts receipts on its own clock. Absence means an empty book through clearance, with no inference from elapsed silence.

| Private addition | First receipt at 1354 | First receipt at 720 | Jobs the two can then pay |
|---|---|---|---|
| Neither | none | none | neither |
| 1350 | from 1471 | none | 1354 → 1475 |
| 1852 | none | from 809 | 720 → 807 |
| Both | from 1471 | from 809 | both |

For the last column give **two further validation units**, one at each reader on that same copy. Each named job precedes any further receipt at its payer. At the end of the first three grants, 1350 and 1852 each hold one unit in every case. The validation jobs are at 1354 and 720. The assay redistributes the source. Use matched undisturbed copies for mechanical or optical tests.

The first unit fills 2136. The next goes through 1993 to 1852. With 1852 full it continues to 1350, and farther if that too is full. With both originally empty the final grant takes 85 transfers to 1350. With only 1852 funded it takes 315, ending 734 → 809 → 720. Observer 809 receives the first distinguishing exterior payment on transfer 314 of this last chain. Transfer indices describe order only.

All four inputs passed under both intake priorities and both traversal directions. Seven programs per input give 112 native trials including the local checks, a double grant at 3647, sending 3647 first, one simultaneous launch and replacing 2136 by 1854. The three simpler inputs informed the forecast for both full, made before that acquisition. The check pairs signed issues and receipts including the marks, compares totals with sequential clearance and decodes the two readings before comparing with the hidden input.

## Why three is the minimum here

Compare neither with 1852 alone. Permit any common exterior grants in cleared batches under ordinary service, with no report from inside except what payments deliver. No schedule timing, extra labels or changes to the doors are available. The proof concerns this input promise and these operations.

1. **Count issues in either order.** A legal payment leaves at least one unit. Moving all grants to the start preserves legality. Compare two complete legal clearings. At the first issue exceeding the other clearing's final count at any worker, its predecessors have issued at most their final counts. Their fixed cyclic door lists have therefore sent it at most the final intake. It cannot have a surplus to issue. Reversing the comparison proves equality of counts, final holdings and collection totals. Ordinary parallel payments can be serialized. A filled station stays filled.
2. **Check the entrances.** Recover vacancies from initially empty loads and signed balances, and next doors from local issues. With one unit follow the next door, advancing it after use, to the first vacancy or collection. The replay examines all 5,950 choices. Let K contain the stations on the extra trail when 1852 is occupied and receives one unit.

   1852 → 1719 → 1588 → 1465 → 1346 → 1467 → 1346 → 1233 → 1126 → 1237 → 1350.

   These stations lie in all three disks. Only 3647 reaches K in one launch and it fills 1350. No single launch visits 1590 or 1721.
3. **A pair including 3647.** Repeating 3647 next fills 3838. With any different second choice, clear either choice first. In the blank case each solo terminal must still retain its unit, including any payment to collection. Their terminals are distinct. Neither is 1852. Both units are accounted for, so 1852 is never reached.
4. **Every other pair.** Clear the first launch. K is unchanged. In the second path every first entry to K except 1852 or 1467 ends within K at 1350, as checked from each entry door. Direct entry at 1467 would have to come from 1590. Its first payment goes to 1721, so 1590 would need a second visit. Before touching K the only way into 1590 is from 1721. But 1721 must first pay 1854 and 1594. Both started empty and the first launch could have filled at most one. This path stops too soon. Thus a path reaching 1852 stops there with the rest of K untouched.
5. **Compare the books.** By step 1 the untouched stations in the blank case stay untouched even with simultaneous grants. In the funded copy the only extra activity follows the displayed trail and stops inside at 1350. No added report reaches the exterior. The common exterior histories therefore agree through either grant, including for a second choice based on the first cleared books.

## A prediction that distinguishes location from amount

Let $y,z$ be the receipt indicators in table order. In contact units the centres lie at $(0,0),(0,\pm\sqrt3)$ and the deposits at $(12,\pm\sqrt3)$. Weight each **additional** job by $(169-|x-c|^2)/26$ at centre c. The two outside readings recover the pre-assay changes exactly,

$$
26(K_0,K_+,K_-)=(22(y+z),25y+13z,13y+25z).
$$

The central weight minus the mean of its neighbours is $3(y+z)/26$. The difference between neighbours is $12(y-z)/26$. If these disks represent the [displaced balls](../../../experiments/tidal_shape/DISPLACED.md), one contact represents length $\ell$, each job adds energy E with unchanged supports, and the corrected matter response obeys $\hbar\Delta S_c=2\pi\ell E K_c$, the ratio of odd to even responses must be **+4, −4 or 0** for 1350, 1852 or both. The gains cancel. A spherical exterior about 1338 with a vanishing geometric dipole would conflict with a nonzero odd area response. [Angular means](MEAN_FIELD.md) give a separate test that allows directional changes.

The chart is two-dimensional. The jobs, their locations and the weights are established. Physical balls, calibrated energy and the entropy and area responses remain hypotheses. The [single-grant entropy test](APERTURE.md) concerns a different set of preparations.

Run **python3 -IBS third_grant.py** here. With the law's NumPy environment run **python3 -IB acquire_third_grant.py** to regenerate and compare the archive in memory.
