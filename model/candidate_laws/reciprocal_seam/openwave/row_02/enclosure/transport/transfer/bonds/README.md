# Which energy differences can two contacts determine?

**Two transfers isolate the change in the lower's price due to its neutral partner.** They give −33/2 in the contact meter and zero in the electric meter. Even granting a calibrated work reading for every local exchange and opening, a price per conserved load remains free. This holds with arbitrary interactions on both contacts.

[Exact ranks and controls](readings.json) · [Calculation](measure.py) · [Independent checks](test_bonds.py) · [Earlier additive reconstruction](../../../../coherent_reference/split/REFERENCE.md)

## What the stations compare

Use footprint 79044661257994 of Level 202, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short address. The [geometry receipt](../escape/readings.json) supplies the enrolled path A = 664, B = 688, C = 644 and the original lower L at A and upper U at B. V means vacancy and D the double. The fresh comparison supplies C vacant, the other preparations, shutters, instruments and compensating charges.

Read the words in A,B,C order. A sharp LUV can be prepared by the ordinary DVV opening. Select zero current, probability ½ over the two private coins. On replicas choose a specified contact for each operation and withhold other services. Distinct supported output orders of a strict service have probability ½ each. Swaps are booked. All work differences below are final minus initial. They use separate copies for the destructive readings.

For an outward sum of −3k thirds on the path, attach k colour triples in order to the start of the enrolled branch

    B–691–689–666–667–665–998–999–996–1016.

Fill the rest with uppers. Close every other link. The tree has no circulation. A and C each read their own charge toward B. The branch is unchanged under every swap or opening on the path. The replay checks Gauss balance before and after each signed write. Comparisons across different k use different compensators. A physical application must independently account for all work on that branch including its interaction with B.

## Recover the price with two more readings

Write H for the assigned energy on the path after subtracting all exterior, apparatus and collar terms. Allow **any** fixed tables F and G with H(abc) = F(a,b) + G(b,c). This includes arbitrary site prices and arbitrary dependence on each bond's own stocks and stationary electric reading. It excludes a term coupling the two ends at fixed B.

The desired insertion is H(LUV) − H(VUV). Suppose two independent calibrations are available in the same unit,

    g = H(VLV) − H(VUV)      lower versus upper at B
    u = H(VVU) − H(VVV)      neutral upper versus vacancy at C.

Transport the upper C→B with the lower held at A. On another copy transport a lower B→A with C vacant. The sum of these changes and the calibrations gives

    H(LUV) − H(VUV) = [H(LUV) − H(LVU)] + [H(LVV) − H(VLV)] + g + u.

Indeed H(LVU) − H(LVV) = H(VVU) − H(VVV) by cancellation of each table. This identity works at any interaction strength. With errors bounded by ε per difference the prediction error is at most 4ε. Adding a missed coupling η times the product of the loads at A and C makes the direct answer exceed the prediction by η. No one swap or corrected opening difference suffices in place of the two brackets for arbitrary tables with these two fixed calibrations.

Even without g or u one can compare the first bracket with H(VUV) − H(VVU), the same upper transfer on a copy with A empty. Subtraction gives the change in the lower insertion caused by keeping B upper instead of vacant.

| Meter | Upper C→B with A lower | Lower B→A | g | u | Insertion at A with B upper | Partner change |
|---|---:|---:|---:|---:|---:|---:|
| Two electric links, squared thirds / 36 | 0 | ¼ | 0 | 0 | ¼ | 0 |
| Two material contacts | −8 | −17/2 | 0 | 17/2 | −8 | −33/2 |
| Contact calculation plus one per load | −8 | −17/2 | 0 | 19/2 | −7 | −33/2 |

The [contact meter](../../../../../row_08/NATIVE_CHANNEL.md#what-survives-a-charge-coincidence) sums eight times the squared load difference and the odd dressed exchange probability, ½ for unequal sharp labels and zero for equal ones. The negative insertion records a decrease in contact energy. The first two rows are calculated responses of separate instruments with separate units. The last is a competing assignment of total energy, leaving every measured contact probability unchanged. There is no reading of an absolute material price here.

## How much freedom is left?

Grant every corrected sharp work difference in this table, including those of the two strict outcomes in each orientation. Collapse repeated coin labels only after the independent collar correction. Ranks count independent linear constraints on H.

| Available differences | One link | Two adjacent links |
|---|---:|---:|
| Number of distinct local price parameters | 16 | 28 |
| All exchanges | 6 | 24 |
| Also all strict openings | 7 | 25 |
| Also the one lower versus upper gap | 8 | 26 |
| Instead include all lower versus upper gaps after the openings | 11 | 26 |
| Openings, exchanges, the one gap and u | 9 | 27 |

On the two links there are 64 words. The two 16-entry tables share four redundant prices depending on B alone. The 48 exchange differences and 32 strict ordered differences give rank 25. Any one corrected strict outcome already adds the last direction after all exchanges. Three independent functions are invisible to all these differences, namely a constant, the number of uppers and the number of lowers, counting a double once in each. The rank proves these exhaust the ambiguity.

An independent check groups words using the native transitions. Two words connect exactly when both occupation counts agree. A function of those counts with no mixed endpoint interaction has zero second differences in each count and zero mixed differences. Both weak bits can be varied separately at either endpoint, including on a double. On the four-by-four count grid this leaves a plane. One link alone still admits nonlinear functions even with every lower versus upper gap.

After granting g the only nonconstant freedom on the two-link path is a common price per total load. **A calibrated neutral insertion u would distinguish the last two assignments and fix that price.** Its electric signal vanishes. It changes total load by one, so ordinary [closed comparisons](../../../../coherent_reference/README.md) need a donor whose work is independently priced. The [booked hand](../hand/README.md) compares holders and leaves that price free. Neither g nor u has been measured here for the complete physical energy. This conditional reconstruction does not set a rest mass.

From RER with the mounted archive and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.bonds
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_bonds"
~~~

The tests use deposited receipts alone.
