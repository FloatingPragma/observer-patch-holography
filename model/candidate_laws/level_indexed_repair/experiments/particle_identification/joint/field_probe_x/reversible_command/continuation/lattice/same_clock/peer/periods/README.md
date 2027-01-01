# Two periods on N’s own clock

**2a and 2b · Two bounded Level 202 preparations.** N hears P every third receipt and Z every ninth under one repeated order. Changing only the order preserves the bills and both mean rates. P’s regular spacing disappears. The bills alone cannot tell N whether it has a steady clock.

The [sender’s own clock](CLOCK.md) puts a stricter condition on this calibration. The P signals can be made regular at N by retiming, but in WPW the P receipts must then be irregular.

## Observer records

Use the [registered preparation](../README.md) with N (33358336), W (32670721), P (33363969) and Z (33358343). Commission with one W grant and retire its deposit. Start counting after N’s second lifetime credit. Give one fresh grant at a time to the indicated worker, clearing each to one of six buyers before the next. Repeat the same three letters 12 times in the short trial and 24 times in a fresh longer trial.

N reads the payer on every arrival. It receives no direct grants during the test. On WWP the six successive triples produce 3, 2, 0, 1, 2, 1 arrivals at N. A triple is a funding instruction. Only receipts advance this observer’s clock.

| Repeated order | Nine payers heard by N, repeated four times in the long trial | Jobs saved per buyer, W / P / Z | Successive P gaps |
|---|---|---|---|
| WWP | WPZWPWWPW | 20 / 12 / 4 | 3 throughout |
| WPW | PWZWPWWPW | 20 / 12 / 4 | 4, 3, 2 repeating |
| ZZP | ZPZZPZWPZ | 4 / 12 / 20 | 3 throughout |

After all transfers, each buyer pays 12 or 24 [ordinary jobs](../bills/README.md) to its adjacent worker. A deposit saves one fresh grant. Each test payment is parked and two separately funded jobs restore the buyer’s door. Each buyer counts its own jobs. These later purchases cannot change earlier arrival order.

## One calibration and its control

Use only the one observed Z gap in short WWP, nine receipts, and the two grants saved by one Z buyer. For an equally long short preparation, predict a spacing of 9 × 2 divided by the corresponding buyer’s savings. Each P buyer saved six, predicting three. Use this unchanged conversion on the longer trials. Both WWP and ZZP pass all eleven observed P gaps and all three gaps of the sparse payer (Z or W). WPW misses seven of eleven P gaps. The dense payer’s forecast of 9/5 can only be an average.

**Which comparison is independent?** Every complete three-door turn of a leaf pays N once and each of its buyers once. All doors return after six triples. Thus mean rates agree with the separately purchased jobs by accounting. Neither a steady spacing nor a phase follows from this identity. N can check the actual gaps without any common time origin. Even the sparse payer shifts from position three in WWP to seven in ZZP. The conversion assumes comparable preparations and leaves physical time per receipt and energy per job undetermined.

## Repetition and reflection

Uniformly averaging over the nine cyclic starts gives stationary statistics by construction. Each isolated pulse train is invariant under time reversal. Together the WWP records distinguish direction. P immediately precedes Z once per cycle and never immediately follows it. For one pulse every d receipts, the normalized centred correlation is 1 at multiples of d and −1/(d−1) elsewhere. Negative lag one excludes a positive transfer for that time-even reading. These are harmonics of one driven orbit. The [decay experiment](../../../MODES.md) uses a different preparation.

The [reader](read.py) enumerates all 84 orders of one to three grants from the commissioned opening. Only WWP and ZZP give two distinct nonconstant fundamental periods among the three single-payer indicators. We used that finite search to select the trials. The longer records test the predictions on fresh executions of known orders. All counts are exact. The mounts are repeatability checks with identical inputs.

Run `python3 -IBS read.py` here to verify the [local books](records.json), peer credits, paired transfers, job requests and periods. With the reference dependencies, `python3 -IB acquire.py` repeats both [native acquisitions](acquire.py) and checks the archive byte for byte.
