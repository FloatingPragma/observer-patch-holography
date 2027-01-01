# When does a clock based on each gateway stop working?

**2a and 2b · OPH-09, OW-26 and OW-27.** On three continuing Level 202 experiments, 7 and 18 read a clock only when they receive a payment. They allow each observer its own price for each kind of entry at each gateway. They use one increasing translation after adding these increments in agreed units. Even with a fresh choice of prices on each experiment, the first impossible comparison arrives at **pair 60** for two openings and at **pair 80** for the third.

[Exact replay from the openings](transfer_clock.py) · [64 pairs](../repeated/books.json.gz) · [16 additional pairs](eighty.json.gz) · [Native extension](eighty_native.py)

The pair numbers above use only paths in the train. [Including the earlier signed history](FULL_CLOCK.md) brings the third bound forward to pair 65. Requiring the same calibration on all three full histories brings the bound to pair 54.

## Which orders are measured?

Use level-indexed repair v0.1, bounded Level 202, seed 1477, the same three openings as [the repeated experiment](../repeated/README.md). The five opening numbers give the funding at 5, 12, 25, 35 and 27. Count a pair of single admissions at 7 then 20, clearing each. Keep all earlier records. $X_i$ means the reading on receipt $i$ at 7 and $Y_j$ the reading on receipt $j$ at 18. The readings sum **all** signed payments through that receipt with the [gateway convention](TARIFFS.md). Issues affect the next reading but have no assigned dates here.

Start with the latest receipt known locally at each of the two readers before the train. Introduce no earlier cross-links. Pass along reachability by matching issues to receipts. At every worker retain the later of two known receipts **from the same reader**. On a receipt at either reader, record the latest receipt of the other connected to it by this order, if any. This calculation uses signed books after delivery. It adds no messages or data to a payment. The laboratory’s alternation sets the order in which to inspect the comparisons. No order inequality is imposed merely because one purchase was earlier.

Write a comparison as $(i,j)$, with an arrow in the required direction. Its gap $g$ is the destination reading minus the earlier reading. Require $g>0$. An increasing common change of dates preserves that test. Testing the latest known receipt suffices by local monotonicity. With strictly positive increments these inequalities also suffice to order the observed receipts consistently with the ticket order on this domain. Other undated events can be placed between comparable dated endpoints, allowing unrelated receipts to share a date. No lower bound on handling or travel is required.

## A first failure and a replacement

The [short experiment](TARIFFS.md) used extra preparations after pair 20. Now let the train continue uninterrupted. The earlier $m=231,h=232$ table first fails on each opening at pair 21. The path puts $Y_{107}$ before $X_{142}$. The table gives a gap of $-7$. These two experiments differ in what the observers paid for.

Here are replacement tables, in gateway order 0, 1, 7. Take the origin at 7 to be zero. The first two fits are retrospective. The last was calculated from the opening before acquiring pairs 65 through 80. The prices are witnesses of consistency up to a specified point. No physical unit or uniquely preferred index is inferred.

| Opening | Last passing comparison | Origin at 18 | Receipts at 7 | Issues at 7 | Receipts at 18 | Issues at 18 |
|---|---:|---:|---|---|---|---|
| 3,3,0,0,0 and 4,0,1,0,1 | 282 | 1266 | 5,96,1183 | 40,5,102 | 229,5,71 | 1080,5,6 |
| 4,1,1,0,0 | 301 | 490 | 1,36,428 | 8,1,48 | 65,1,11 | 436,1,1 |
| 4,1,1,0,0 | 382 | 689 | 1,52,65 | 1,1,69 | 83,2,16 | 76,1,1 |

The second table works through pair 64. Its next failure was predicted to be $X_{240}$ before $Y_{218}$ at pair 65, with gap $-1$. That exact reading occurred on the extension.

## No other fixed prices can repair the next comparison

Each gap is linear in the twelve prices and the difference of origins. Multiply the gaps by the last column and add. The gap values shown are for the first and last replacement tables. The cancellations hold for **every** table and can be checked just by adding the signed entry counts in each prefix.

| First two openings | Pair | Comparison number | Gap | Multiplier |
|---|---:|---:|---:|---:|
| $Y_{140}\to X_{172}$ | 37 | 164 | 5 | 1 |
| $X_{174}\to Y_{143}$ | 37 | 169 | 5 | 2 |
| $Y_{168}\to X_{195}$ | 46 | 215 | 5 | 2 |
| $X_{214}\to Y_{189}$ | 54 | 255 | 5 | 1 |
| $Y_{203}\to X_{226}$ | 60 | 281 | 63 | 1 |
| $X_{227}\to Y_{204}$ | 60 | 283 | −98 | 1 |

The sum is **minus the price of one receipt at 7 through gateway 0**. Even if this price vanishes, the sum cannot be positive. Thus every fixed table fails by comparison 283 on each of these two openings. The first replacement shows this bound is sharp.

| Third opening | Pair | Comparison number | Gap | Multiplier |
|---|---:|---:|---:|---:|
| $Y_{168}\to X_{195}$ | 46 | 211 | 2 | 1 |
| $X_{214}\to Y_{189}$ | 54 | 251 | 1 | 1 |
| $Y_{203}\to X_{226}$ | 60 | 277 | 2 | 1 |
| $X_{242}\to Y_{221}$ | 66 | 311 | 1 | 2 |
| $Y_{260}\to X_{275}$ | 80 | 383 | −9 | 1 |

The sum is **minus twice the same price**. Before the new purchases the prediction was that the first 382 would pass with the last table and the next gap would be $-9$. Both held. The sign on comparison 383 comes from an actual chain of payments ending with 16 paying 7. The negative value is the *signed gap predicted by the table*. The recorded order itself is consistent.

## Scope and replay

The short [direct-ticket counterexample](GATEWAYS.md) requires dating issues. This longer exclusion uses receipts alone. It leaves open prices depending on the prior history, different nonlinear conversions at the two readers and physical clock calibrations from other instruments. The comparison does not infer a universal time, a signal speed or an acceleration.

Run `python3 -IBS transfer_clock.py`. It computes the paths from the three openings and the two emitters, then reconstructs every path from both ends of each payment. The reader checks all 384 archived and 32 new releases. In the reference environment `python3 -IB eighty_native.py` regenerates the third train in both traversals, with the first 128 releases checked against the earlier bank.
