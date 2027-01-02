# Can the measured source pay for a job?

**2a and 2b · OW-26 and OW-27 · forecast before native acquisition.** On the [1477 patch](MOMENTS.md) open empty loads at all even exterior stations at most nine contacts from the 145 interior sites I. Keep one unit at every other working station. Use a fresh copy for each preparation. After clearing the source, top up each load by one unit together. A job is an issue by that load before it receives another payment, with the recipient recording the matching contact. Count at most one job per load. Then pay four isolated probes at 1360, clearing after each.

A calculation from the cyclic doors selected the array size. I expect these readings at both priorities and both traversals.

* Blank gives no jobs. Northern gives 187 jobs among 265 loads. Move one unit from 1739 to 1574. The same 187 loads should still pay, yet the first probe should change from 3,124 to 110 transfers.
* Remove one unit at 1739 from northern. Only 1350 should lose its job, a payment to 1471.
* Shorten the array to at most seven contacts. Northern and the internal move should give 183 and 182 jobs among 205 loads, with four and five payments to collection before top-up. Load 1854 should pay 1721 only on northern. With the array topped up both preparations should recover their respective ordinary probe paths.

## Results

**The number of jobs and every named control matched.** The same 187 workers paid after either full northern purchase with the nine-contact array. Three paid a different neighbour after the internal move. Observer 1344 paid 1251 instead of 1231 on northern, 1580 paid 1709 instead of 1457, and 1584 paid 1713 instead of 1461. All four probe paths were predicted from the measured profile in each funded case.

[Signed books and paths](load.json.gz) · [Native acquisition](acquire_load.py) · [Exact replay](load.py)

| Maximum contacts | Preparation | Jobs | Lost to collection before top-up | Transfers on the four probes |
|---:|---|---:|---:|---|
| 9 | Blank | 0 | 0 | 2876, 1178, 3072, 252 |
| 9 | Northern | 187 | 0 | 3124, 838, 794, 475 |
| 9 | Internal move | 187 | 0 | 110, 2648, 932, 1099 |
| 9 | One removed | 186 | 0 | 134, 2828, 932, 736 |
| 7 | Northern | 183 | 4 | 3124, 838, 794, 475 |
| 7 | Internal move | 182 | 5 | 110, 2648, 932, 1099 |

### How the work is read

The laboratory supplies a modified opening on the same bounded Level 202 component, seed 1477, placement zero. Only the initial holdings of the loads change from one to zero. Each trial uses the ordinary service twice with the probe tests following on the same books. The source is always inside I. The signed books run on local receipt clocks. A probe length is a payment count.

At the first clearance each load holds zero or one. Give each one fresh unit, with no other funding. They are all on one lane. No other station can issue until one of them does. Every previously filled load therefore makes an issue before its next receipt. An empty one cannot. Check each first issue against the paid worker's incoming contact by directed ordinal and mask. Later returns cannot score again. On northern with 265 loads, the loads had already made **3,085 issues** before top-up. Counting all those as stored work would repeatedly count circulating units.

The independent amount reading is the number of jobs plus the earlier signed issues to collection. To prove this, sum the balances at the first clearance. Internal transfers cancel. All initially full workers return to one. Each counted load has gained exactly one. This argument requires a closed budget and the specified initial loads. The inserted test grants are separate from the source. With no prior funding the same top-up produces zero issues. For a single local job a saved unit reduces the required direct funding from two to one before any new receipt. Testing one copy per setting with both priorities and both traversals gave 24 trials.

### Predict the locations and probes without the grant list

1. Before top-up, take the [boundary measurement](MOMENTS.md) on the loaded books. Use 50 signed rim books. Each interior worker reports its first paid door and the residue of its issue count modulo three, giving its next door. All interior workers issued in the funded tests. The full interior balances still hold. The boundary weights agree exactly with the separate ordinary survey for northern and the internal move.
2. Use [the least representative](PREDICT.md#why-the-source-is-sufficient) of the measured weights. Route it with the same empty loads. Each load retains its first incoming unit. Check that every interior site issues and the last paid doors contain no cycle. For any compatible actual source, add the corresponding complete turns in I to the proposed counts. This leaves the terminal holdings and last paid doors unchanged. Thus the weights predict the filled set and its next issues.
3. To verify step 2 when loads may remain empty, a legal order cannot first exceed the proposed counts because a further payment requires a surplus. If it stops short, each worker with an unused tail has proposed terminal holding one since it was to pay. Its actual terminal holding is at most one. So its unused issues number at most its unused intakes. Summing forces equality and no unused payment can leave that set. Last doors would then cycle.
4. Top-up restores the ordinary total funding at **every** worker, including those loads that filled. The actual service before top-up is still a legal sequence if all the top-up funds were available at opening. Hence the cumulative issue counts after this second clearance are exactly the [ordinary totals](RADIAL.md#audit). All stocks are one and all next doors agree with the ordinary purchase. This fixes every subsequent isolated route, including every issue on the four held chains. It need not restore the order of earlier postings or their carried pages.

The job count measures recoverable funding in a supplied load. It gives a conserved work comparison for this particular task. It does not establish a physical energy per unit, the energy carried by each recurring signal, a free probe mass or a gravitational coupling. Equal numbers of successful jobs can accompany different signals.

Run **python3 -IBS load.py** here. In the simulator environment **python -B acquire_load.py** repeats the native trials.
