# When can two receipt clocks read the bill?

**2a and 2b · OW-02/03.** Compare only complete cycles of work on the occupied Level 0 opening 5007. If all funding enters at 0 or 1, observer 22 can predict W's receipt count. By also asking 1, the observers can recover how many units were admitted and how many payments the 38 workers made. A different choice of donors keeps the two readings at 22 and W and changes both bills.

[Native records](cycles.json.gz) · [Finite proof checks and acquisition](cycles.py) · [Pricing W's next job](SCAN.md)

## What a cycle means

At each site the count of issues must be divisible by three. All receipts must have been paid onward and every working site must be back to one unit. These conditions are checked from the tickets and the inventory balance. The gates, sources and boundaries of the block are supplied. Let $C_i$ count incoming payments during the block, $G$ count grants and $H$ count issues, including payments to collection.

| Cleared grants | $G$ | $C_1$ | $C_{22}$ | $C_{35}$ | $H$ |
|---|---:|---:|---:|---:|---:|
| 162 at 0, the [original scan](SCAN.md) | 162 | 147 | 117 | 78 | 5,670 |
| 162 at 1 | 162 | 258 | 126 | 84 | 5,670 |
| Six repetitions of 0 then 1 | 12 | 15 | 9 | 6 | 420 |
| 32 through 37, twice | 12 | 6 | 6 | 4 | 228 |
| 32 through 37, three times | 18 | 9 | 9 | 6 | 342 |

For the last four rows we prepared the same three starts as in the price comparison, 25 alone, 25 then 21, and 25 then 32. Each grant clears before the next. The new measurements matched the routing predictions on both receipt priorities and both traversals. Worker 1 can distinguish rows three and five. Observers 22 and 35 cannot do so from their two counts alone. Rows three and four also show that equal funding need not buy the same number of payments.

Across the three starts all four blocks preserve the later compact probe words of all 38 workers. In particular, on the two winning starts the second echo after the block still takes two or fourteen hops. Its route is supplied by the [separate payer comparison](ECHO.md). The aggregate clock formula alone does not select it.

## A finite implication for every closed block funded at 0 and 1

Let $d_i$ be the number of whole turns made at site $i$ and $g_i$ its direct grants. Each turn sends one payment along each of its three contacts. The measured contacts are reciprocal within the working region. Write $M$ for its adjacency matrix. Balance gives

$$
C=Md,\qquad (3I-M)d=g,\qquad H=3\sum_i d_i.
$$

This has at most one solution. Extend the difference of two solutions by zero at collection. A positive maximum would have to propagate through all three contacts to collection. Every site has such a path. Apply the same argument to a negative minimum. The [checker](cycles.py) verifies these graph premises on the doors recovered from the opening's observer records.

The two pure columns in the table solve these equations at **all 38** sites. For $a$ grants at 0 and $b$ at 1, the response is therefore $a/162$ times the first column plus $b/162$ times the second. Eliminating the unknown grants gives

$$
2C_{22}=3C_{35},\qquad G=(37C_{22}-3C_1)/24,\qquad H=35G.
$$

For six pairs the full prediction is the sum of the two columns divided by 27. Every receipt count agrees. The independent issue total is counted directly on the payers' books. Also, on either pure source the other site gets $147/3=49$ turns per 162 grants. Since 49 and 162 are coprime, a positive pure block cannot close earlier. The minimality concerns the number of **paid grants**.

The formula applies when the block closes. Earlier preparations cannot spoil closure of a measured cycle under ordinary one-at-a-time grants. The [clearing theorem](../../charge/coverage/all_sites/README.md) allows the cycle to be moved before those grants when computing final hands and directed totals. Its working balance and hands there return to their starting values. Subtract the totals of the preliminary grants. The cycle's directional totals are unchanged, though their order and the recorded dates can change.

This is a common calibration of receipt counts and funding on one family. It gives no duration to a silent interval, physical energy to a grant or autonomous oscillation to a funded cycle. The two control rows explicitly violate the funding formula outside its donor restriction.

Run `python3 -IBS cycles.py` here. `python3 -IB cycles.py --native` reproduces the new archive with the simulator dependencies.
