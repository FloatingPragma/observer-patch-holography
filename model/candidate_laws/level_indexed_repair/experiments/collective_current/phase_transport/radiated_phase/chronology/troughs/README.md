# Two incomparable trough readings have the same recorded source

At home 65180, payments from 65157 and 65171 took consecutive pages 1 and 2. Both payments precede all six receiver readings below. The first positive crest at 64157 also precedes each negative trough. On this Level 202 preparation the three receivers confirm a positive crest when all three neighbours have paid and their next issue closes the intake. The ensuing trough has only the named clock payer. The blank and both single-arm releases give zero at these appointments. [Source and single-arm controls](../../README.md) · [460 observer books](../books.json.gz)

| Observer | Clock payer | Crest’s last receipt → closing issue | Trough’s sole receipt → closing issue |
| --- | --- | --- | --- |
| 64157 | 64132 | 9 → 10 | 15 → 16 |
| 62751 | 62748 | 21 → 22 | 27 → 28 |
| 62737 | 63112 | 33 → 34 | 39 → 40 |

Pages are numbered from one in each observer’s own book. The three crest confirmations have a signed path from the first to the second and from the second to the third. For the troughs, **64157 and 62751 are incomparable, as are 62751 and 62737**. The first trough does precede the third. These results hold both for the receipts and, separately, for the subsequent issues that confirm the readings. Waiting one source-clock receipt moves every listed page number, including the two at 65180, six places later and preserves all the relations.

**Why a missing journal cannot supply either path.** The reader follows consecutive local pages and matches payments across observers by directed door, ordinal and payload. It checks 20,726 internal payments on the immediate launch and 22,024 on the delayed one. In the immediate launch the trough issues fall in ordinary service layers 10, 18 and 26; the receipts are one layer earlier. The corresponding slots are four layers later on the delayed launch. The [support archive](../../support/README.md) dates these records on the same local opening. Each receiver’s full dependency neighbourhood for the listed event lies within the matching 44-contact preparation.

A chain can cross at most one contact per ordinary service layer. There are at most nine possible crossings from one adjacent appointment through the other, counting both endpoint layers. From the three observers the nearest register absent from the archive is at least 13, 11 and 7 contacts away. Leaving the retained books and returning to the next observer would therefore require at least 24 or 18 transfers respectively. All mounted source payments were already complete. The layer bound rules out an unrecorded detour while the signed books rule out an internal path.

**The same two clock appointments can change their causal relation.** In both runs, page 27 at 62751 is its fifth receipt from 62748. Page 39 at 62737 is its seventh receipt from 63112. The signed receipt byte is identical at both sites across runs. On the immediate launch these two events are incomparable. With one source-clock receipt of delay, the first precedes the second through 62748, 62739 and 62742. The two appointments now close bright intakes instead of troughs. Other pages in the notebooks change. Even the same clock ordinals, partners and local receipt payloads admit different orders across the two source preparations.

**What can be shared.** These receivers detect the same source-responsive negative lobe at two events neither of which caused the other through the signed order. A common ancestor is compatible with spacelike separation. Distinguishing that interpretation from an available signal path which went unused requires an independently tested signalling capability or a clock-and-range constraint. The service-layer bound certifies a limit on paths in this execution; measuring elapsed time or an invariant speed requires the observers' own calibrated apparatus.

Run `python3 -IBS read.py` in this directory for the complete archive-only check.
