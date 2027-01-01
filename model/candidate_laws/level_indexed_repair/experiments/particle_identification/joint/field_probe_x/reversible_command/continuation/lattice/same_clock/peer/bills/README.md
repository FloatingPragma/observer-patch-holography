# Two rates in the bills for ordinary jobs

**2a and 2b · Registered N and W, both bounded Level 202 mounts.** Six buyers each perform one job. Four can pay with deposits from the experiment. The other two request a fresh grant. Which buyers need that grant varies. The bills reproduce both decay rates previously seen in the [two observer readings](../README.md).

| Order of the first four grants | Buyers whose savings are counted | Mean jobs financed by deposits | Correlation at 19 N receipts | At 38 |
|---|---|---:|---:|---:|
| PNNW | W’s pair | 5/3 | 7/16 | 49/256 |
| PNNW | Z’s second buyer | 1/3 | 1/16 | 1/256 |
| NNNN | W’s pair | 4/3 | 7/16 | 49/256 |
| NNNN | Z’s second buyer | 5/9 | 17/80 | 101/1280 |

These are exact centred correlations on 2,304 two-command windows per run. We used the earlier commands and the finite transition table to design these comparisons. The new measurements are the paid jobs. The repetitions use the same inputs.

## What was purchased

Use the [previous job standard](../../../../../../outlet_zeros/anchor_probe/README.md) with one fresh grant saved for each job paid from a deposit. Register N (33358336) and W (32670721) before launch. Take the commissioned reading once and then another after each of the 2,305 commands. Use PNNWWPNNWP for each inquiry. The control groups exactly the same grants as NNNNWWWPPP.

Retire unrelated deposits as they arrive. Keep the deposits from the first four inquiry grants. Every buyer now has zero or one extra unit. Buy a job from each, using a fresh grant only where needed. Each buyer pays its neighbouring worker. Set that payment aside and fund two more jobs separately to restore the buyer’s door. Complete the remaining six inquiry grants.

Each run buys 13,836 priced jobs, of which 9,224 use deposits and 4,612 need fresh grants. The 27,672 restoration jobs are extra. The controller supplies the purchase points, custody and funding. Buyers count completed turns. The lag labels use N’s local credits, 14 per command and five per inquiry. W receives two additional buyer payments during each inquiry. Using only its direct arrivals from N, W still reads every answer in the PNNW experiment.

## Why the rates differ

For PNNW, buyers 32670726 and 32676864 together save two grants except when A=1, when they save one. Buyer 33358340 saves one exactly for (A,B) equal to (0,0), (1,2) or (2,0). It succeeds once per A. Thus the first bill depends only on A and the centred second bill averages to zero at each A. The [transfer theorem](../../../MODES.md) gives their respective decay factors. In the grouped control the second bill’s variance splits 2/5 slow and 3/5 fast, predicting the different products above. No parameter was fitted to the new bills.

**Four grants are minimal for a nonconstant bill depending only on A** using just cumulative deposits at the six buyers. Connect two A values if some choices of B give identical deposit vectors. The bill must agree along each edge. All four one-grant and sixteen two-grant orders give three edges. Of 64 three-grant orders, 55 give three edges and nine give two. Every graph is connected. PNNW separates A=1.

**Work and energy.** These instruments measure where a job can be financed. The six buyers always save four grants together. Across the whole ten-grant inquiry each W or P buyer receives twice and each Z buyer once, for every initial answer. The changed ordering and the price of the inquiry therefore matter. Identifying a decay as an energy gap would require an independent energy comparison.

**Can another observer tell where the work happened?** A [separate echo after purchase](return/README.md) distinguishes two allocations of four jobs. The launch date itself moves, and one later return changes which two receipts share an intake. The experiment uses a different purchase sequence.

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) scores fresh-grant requests before checking the [finite predictions](modes.py), all local books and the [deposited records](jobs.json.gz). Each run checks 275,203 two-sided payments plus 2,306 restoration issues to the collector. With the reference dependencies, `python3 -IB acquire.py` repeats the [native acquisitions](acquire.py) and verifies the archive.
