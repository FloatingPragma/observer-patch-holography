# Calibrating the pointer when payments can return

**The original 144-position meter identifies three different triple preparations with the reference W and three with zero. A second, 55-position reading on the same runs separates all six from their proposed references.** Both meters can be right. The larger one has completed one, two or three extra turns.

A [matched reference and side-payment test](zero/README.md) resolves the discrepancy for one pair of preparations. [Seven exterior observers](OUTSIDE.md) can also recover the hidden input counts without the five interior reports.

## 2a and 2b · The live measurement

Use the four [Level 202 openings](../README.md) and the calibrated strip C, W, M, J, K = 32674321, 32674416, 32674423, 32674418, 32674429. Every strip worker holds one resident at both ends of the trial. Admit a batch together, allow ordinary service everywhere and clear. On a copy, give each strip worker two grants. Its first paid door identifies its ready door before this inquiry. Advancing a door once per payment also identifies the preceding door modulo three, including on an untouched worker. Read all five and use the original [144-position calibration](../../matched_intake/working_phase/README.md). The blank gives position 23.

This mounting uses the same inlet multiplicities as the [earlier equal-part and composite tests](../../matched_intake/working_phase/EQUAL_PARTS.md). Here a direct grant at C controls for the original captured payment. The apertures stay open. The phases below refer to paid door settings. Each worker orders its own issues and receipts. The apparatus specifies when the next inquiry starts after clearance. No period in seconds or common clock is assumed.

| Inlet grants | Raw change | From exterior payments | Corrected change |
|---|---:|---:|---:|
| C | 81 | 80 | 1 |
| C twice | 82 | 80 | 2 |
| W | 91 | 88 | 3 |
| C and W | 92 | 88 | 4 |
| C four times | 105 | 101 | 4 |
| M | 104 | 96 | 8 |
| Both preparations of 4 together | 41 | 33 | 8 |

One C produces incoming exterior counts $(1,1,0,1,1)$ at the five strip workers. The same counts recur with two direct C grants. The seven payers' own issue records give the correction. Withholding it breaks even the doubling test. As an independent check, each interior worker's earlier issue count minus its receipts measures its direct funding because the holding returns to one. No earlier funding label enters either decoder.

## 1 · Why the correction transfers

Normalize a payment at C to one. For each worker of a path of length $n$, set $g_0=0$, $g_1=1$ and $g_{j+1}=3g_j-g_{j-1}$. Give all exterior stations zero weight modulo the closing value $g_{n+1}$. A full turn pays each neighbour once. This gives the five weights $(1,3,8,21,55)$ modulo 144 and the first four modulo 55.

For ready door $h$ at worker $i$ leading to $v$, increase a local offset by $g_i-g_v$ on advancing the door. This closes after three issues. The sum of offsets and weighted holdings is unchanged on internal payments or payments out. An incoming payment from outside adds the receiver's weight, exactly as a direct grant there would. When the holdings agree at both cuts, subtracting all such exterior receipts from the position change gives the weighted **direct** input. This statement includes every return.

[The finite check](two.py) uses all 144 positions from both original calibrations. Projecting to the first four workers gives 55 distinct tuples. It checks every elementary translation at both sizes. The short aperture counts K paying J as an exterior receipt. A direct grant at K drops from the short sum, precisely because 55 is zero modulo 55. Thus these are two reductions of the same inlet price. They share four workers.

## 2a · A second reading resolves the wraps

The [original input programs](../../matched_intake/working_phase/parts_program.py) comprise three pairs $u_i,d_i$ of seven payments each. Each triple costs 21 payments. The table gives the corrected readings on all four openings.

| Batch | Four workers mod 55 | Five workers mod 144 | Nonnegative inlet price |
|---|---:|---:|---:|
| W | 3 | 3 | 3 |
| $u_0u_0d_0$ | 50 | 3 | 435 |
| $u_1u_1d_1$ | 37 | 3 | 147 |
| $u_2u_2d_2$ | 16 | 3 | 291 |
| Blank | 0 | 0 | 0 |
| $u_0d_0d_0$ | 47 | 0 | 432 |
| $u_1d_1d_1$ | 34 | 0 | 144 |
| $u_2d_2d_2$ | 13 | 0 | 288 |

No bound is needed to distinguish the readings. For the last column use the nonnegative gains above. At most 21 direct payments cost at most 1,155. Two integers giving both residues differ by a multiple of 7,920, so this interval gives a unique price. One of each component gives 289, 97, 193, respectively, reducing to 1, 97, 49 on the long dial. The earlier two batches of 4 pool to 8 on both dials. Two batches of 76 pool to 152, giving 8 and 42 on the long and short dials. The impossibility of equal additive halves for an odd reading on the original meter survives.

**Could other whole turns fix all the equalities?** Even on the long meter alone, require an exact additive integer calibration with W fixed to 3. If C + W equals four C and the pooled pair equals M, then C = 1 and M = 8. If the first two triples equal W and zero as integers, $u_0=2$ and $d_0=-1$. Their actual inlet lists give $2d_0-u_0=C-M+7J$. Thus $7J=3$, impossible for an integer. The exact reference matters. Dropping the exact middle comparison, the alternative weights $(1,3,152,21,-89)$ give ordinary totals 3 and 0 for the first pair of triples, but miss the measured short-aperture comparison. This tests simultaneous interpretations of the readings. It does not exclude other charge probes.

**Signed-source control.** In the 36 single-donor trials, twelve positive and fourteen negative donors leave the raw pointer unchanged on each opening. All 36 give zero corrected input because none directly funds the strip. On the odd pair in the [earlier trial](../README.md), a local substitute for the long release changes the raw displacement from 139 to 75. The exterior correction changes with it. The source ledger and the aperture answer different questions.

## Replay

[Initial plan](PLAN.md) · [Main archive](books.json.gz) · [Additional simultaneous programs](parts.json.gz). Run `python3 -IBS read.py` and `python3 -IBS two.py` here. The independent replay checks 212 trials plus 100 composite and calibration trials. For native service at both collar widths use `python -IB acquire.py` and `python -IB acquire.py --parts` in the project environment. These checks cover every compact payment including those outside the strip.

[One shared zero](zero/README.md) gives +2, −1, +3 and 0 with the same side-payment controls on both apertures.
