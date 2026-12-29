# Does four-way funding parity affect the interior entropy?

**Yes on two of sixteen new openings.** At cut 3 of opening 1524 the complete interior journal entropy responded identically to favouring even funding parity and to favouring donor 3. On opening 1525 the responses had opposite signs. At cuts 4 and 5 the parity response vanished on every opening. We enrolled every consecutive seed from 1510 through 1525 before acquiring their journals. [Registered plan](PLAN.md)

On each bounded Level 202 opening, one unit went to either 0 or 3. Optional one-unit grants were available at 9, 4 and 6. Even parity means an even number of set bits among “donor 3”, “funded 9”, “funded 4” and “funded 6”. The parity comparison varies their joint frequencies while preserving every one-, two- and three-bit marginal. At the reference all sixteen complete histories have equal weight.

| Opening | Cut 3, donor and parity | Cut 4, donor and parity | Cut 5, donor and parity |
|---|---|---|---|
| 1510–1519 and 1523 | 0, 0 | 0, 0 | 0, 0 |
| 1520 | ln(4)/16, 0 | 0, 0 | 0, 0 |
| 1521 | −ln(16)/16, 0 | 0, 0 | 0, 0 |
| 1522 | ln(16)/16, 0 | ln(16)/16, 0 | 0, 0 |
| 1524 | −ln(4)/16, −ln(4)/16 | 0, 0 | 0, 0 |
| 1525 | ln(27)/16, ln(3/4)/16 | 0, 0 | 0, 0 |

The entries are entropy slopes in nats per unit of the registered exposure parameter t. Preparation j has weight (1+t sⱼ)/16. The sign sⱼ is positive for donor 3 in the first comparison and positive for even parity in the second. For a particular original interior book, dⱼ is the number of distinct compatible exterior completions. Its reference probability is dⱼ/16. Differentiating the Shannon entropy gives S′(0) = −Σⱼ sⱼ ln(dⱼ)/16. The expected log number of completions has the opposite derivative. The reader computes exp(16S′) as an exact rational and checks S′ by numerically differentiating the original class probabilities. Donor probability is (1+t)/2, so its t slope is half the earlier slope per unit donor probability.

The [full readings](readings.json) retain the individual blanks, each setting’s completion count and class, both exact slopes, and all local exterior reports. On 1525 the cut-3 interior left three completions for donor 0 and masks 0, 2 or 4. Those three preparations have identical interior books. Donor 3 and masks 2 or 4 share a different interior with two completions. All sixteen multiplicities enter the slopes.

## Can observer 4 read the completions?

After each of the 256 ordinary source clearings we mounted the existing exterior survey. On its local pages between two receipts from 13, observer 4 recovered the options at 4 and 6 on every trial. Across **714 original interior classes** in the 48 opening/cut comparisons, its answers distinguished every exterior completion. The new interior-side words stayed identical within every original class, including those with several completions. Each reporting trial serves all three cuts. [Source and reporting journals](books.json.gz)

## A future comparison of geometry

On 1524 and 1525 the measured entropy slopes at the middle and outer markers are zero for both exposures. On the [weak spherical shell branch](../../../../shell_survey/WINDOWS.md), let U be the inner-shell average of the signed change in r²(2g_lens−g_motion). If both exposures use the same surveyed physical reference and entropy-to-area calibration within an opening, and the physical residuals vanish, the common coefficient of the cut-3 entropy slope cancels.

| Opening | Predicted U(parity) / U(donor) |
|---|---|
| 1524 | 1 |
| 1525 | ln(3/4) / ln(27), a negative ratio |

The physical survey can instead test U(parity) minus the predicted ratio times U(donor), avoiding division by an unresolved donor reading. Uncertainties in the residuals, motion and lensing must be propagated; a sign or ratio test needs adequate resolution. Each opening can have its own physical conversion. The source slopes above are measurements on held openings. The geometrical readings are prospective predictions under the stated bridge.

## Replay

Run `python3 -ISB read.py` for the compact journal and entropy checks. Run `python3 -IB acquire.py` with NumPy to reproduce the full initial clearances, all source and reporting books, and each warm-tape digest. Both accept `--area` pointing to the enclosing `annular_balance` directory. To check the full distributed warm files directly, additionally pass `--warm-dir PATH`. The reader verifies their compressed and decompressed SHA-256 digests and reads 4's warm credit. Native acquisition also compares regenerated tape bytes.

The [warm manifest](warm-manifest.json) covers all 212,337,392 warm paid entries and gives the sizes and digests of the sixteen complete compressed tapes. For each opening the decompressed stream follows the sorted working-home indices from the shared contact map. Each home has a four-byte little-endian word count followed by its ordered native journal. The compact source and follow-up books are included here. [Package checksums](SHA256SUMS)
