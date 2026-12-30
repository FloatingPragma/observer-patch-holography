# Which part of the three-ring instrument reverses the reading?

On the complete Level 3 sphere, two independent panels read **(4,4,7)** after a central reversal and **(4,0,1)** after an equal-cost return. Swapping just the external drives delivered to the two auxiliary rings swaps the answers. Both panels still read the reversal when the source ring receives no commands at all.

This tests observer measurements and agreement (2a, 2b), for the spin comparisons in OW-06 and OW-07. Neither panel measures a relative interference phase in this setup. The outcome establishes when a calibrated, reversible response appears on this apparatus. To attribute it to a particle, a held product must transmit a distinction that the receiver can resolve while the auxiliary inputs are held fixed. This crossover gives the same auxiliary books in that comparison. [Level 3 return calibration](../RETURN_PLAN.md) · [Earlier opposite-port instrument](../OPPOSITE.md)

## Observers, controls and units

The mounting, pilot orders and calibration use the published Level 3 experiment at its registered offset `00`. The central command word is `BAABBBBBBAABAA`; the return word is `BBBAAAABBBABBA`. Both contain six A and eight B. The earlier Level 2 transition graph fixed their intended operations before the new acquisition. At all 120 openings the first acts as the registered central involution and the second as the identity. The new Level 3 experiment uses one common opening.

A pays repeated grants at donor slot 2 of the first ring until three workers report their last issue went outside the ring. B probes the ring, reads its two catchers, and then uses the same stopping rule at donor slot 5. On each B, observers 257 and 156 count the pilot receipts preceding the one worker receipt on their own eight-entry pages. Calling those counts *a* and *b*, the mounted controller requests `(a+b−1) mod 3` copies of U followed by `(a−b+1) mod 3` copies of V. Each copy directs both auxiliary rings to fund specified workers until their own three-worker stopping conditions hold. An open-loop tape lists the donor for **each single grant** on each auxiliary ring. Its replay never consults the source receipts or the remote stopping reports.

Each terminal observer gives the position of a single arrival among seven local pilot marks. Using the existing lookup tables, panel I reads six books at 262, 259, 11, 98, 198 and 195. Panel II uses 12, 513, 51, 243, 44 and 664. Neither decoder receives the command, controller requests, grant tapes, other panel, or source books. An answer is a triple of calibrated labels, one per ring. The grant and transfer counts below measure applied work. None of the comparisons requires elapsed time on a shared clock.

| Source commands | Auxiliary drive | Both panels | Admitted grants | Paid contacts |
| --- | --- | --- | ---: | ---: |
| Idle | Off | (4,0,1) | 0 | 0 |
| Central or return | Off | (4,0,1) | 520 | 888 |
| Central | Live control | (4,4,7) | 2,346 | 6,366 |
| Return | Live control | (4,0,1) | 2,346 | 6,366 |
| Central **or** return | Recorded central drive | (4,4,7) | 2,346 | 6,366 |
| Central **or** return | Recorded return drive | (4,0,1) | 2,346 | 6,366 |
| Idle | Recorded central drive | (4,4,7) | 1,826 | 5,478 |
| Idle | Recorded return drive | (4,0,1) | 1,826 | 5,478 |
| Central twice | Live control | (4,0,1) | 4,912 | 13,392 |
| Idle | Recorded drive from both passes | (4,0,1) | 3,872 | 11,616 |

Counts exclude the common opening and closing survey. The central and return source books differ even though their first-ring terminal labels are both 4. Each source uses 520 grants and produces 888 contacts. The auxiliary grant split is 942 and 884 for the central drive, and 866 and 960 for the return. The matched budget applies to the whole apparatus. Each run uses fresh copies of the same opening.

**Why restoration requires a fresh stop.** The live two-pass source returns exactly the same eight controller requests on each pass. The second pass starts the auxiliary rings at different door positions, so it takes a different sequence of individual grants to satisfy their stopping conditions. Repeating the *first-pass* tape twice with the source idle consumes 3,652 grants and 10,962 contacts. Panel I then reads (4,7,7). Panel II reads 4 and 7 on its first two rings, but its last receipt pair (5,3) lies outside that ring's eight calibrated pairs. The disagreement is exposed by the blind readers. Replaying the complete two-pass tape restores the opening on both panels.

## Why the crossover transfers

All source workers, rims, pilots and pilot neighbours involved here belong to a set of 34 sites. Each auxiliary ring uses 28 other sites. The three sets are disjoint. During the drive, every ring worker's three doors lead either to another worker in the same ring or to its own rim. Each funded unit is withdrawn at that rim before another grant. Each pilot pays its three neighbours, and all three receipts are withdrawn. A grant therefore changes stock, doors and books only inside its own set. Induction over cleared grants makes each set's history a function of its opening and its own drive, independent of the interleaving. In every closing survey each of the six exits is used once. The four seeded rim workers forward to their own terminal receivers. The reader verifies these contacts and consumes every journal entry. This argument concerns these grants, withdrawals and surveys on the connected sphere.

The measured causal path in live operation is from the two local receipt counts through the supplied controller to the auxiliary payments. A controller acting on separate local memories consequently reproduces this central reversal, including the two-panel agreement and restoration. To distinguish transport of a spin or gauge response, repeat the experiment with the same auxiliary grants, add a physical product exchange or shared contact, and predict a different receiver record from that exchange.

## Reproduce

Run from this directory inside the repository. The reader uses only the Python standard library. The native run uses the repository's Python environment with NumPy and its usual C compiler.

```sh
python3 -IB read.py
python3 -IB acquire.py
```

[Raw observer books, membership, drive switches, requests, tapes and doses](books.json.gz) · [Independent reader](read.py) · [Native acquisition](acquire.py)
