# Which phase reaches a detector?

**2a and 2b · A staged experiment.** P's [timing measurement](README.md) and F's payments supply the instructions for the [three-pair detector](../../../choice/trine/quarter/README.md). We use the existing native records for the matching straight writer on complete Level 4 and two bounded Level 202 mounts. The controller translates between apparatuses. The experiment does not show a signal travelling between those sites. All fractions count a specified list of trials once each.

In each run the junction multiplies three incoming signs. The terminal counts a mask 5 on its first receipt at setting N. Place three units on the slow branch and count how many go to S. The [predictions](SLOW.md) hold on all 32 source histories and all three detector mounts.

| Units at S | At X | Positive Z | Positive L | Positive R | Positive M | Positive N | Terminal clicks at N |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 8/32 | 24/32 | 16/32 | 12/32 | 28/32 | 7/32 |
| 1 | 2 | 8/32 | 24/32 | 16/32 | 28/32 | 12/32 | 3/32 |
| 2 | 1 | 8/32 | 16/32 | 16/32 | 12/32 | 20/32 | 5/32 |
| 3 | 0 | 8/32 | 16/32 | 16/32 | 20/32 | 12/32 | 3/32 |

In the first two rows the distribution of **every exterior book together** agrees at all six settings other than M and N. The conclusion includes the entire Z measurement. The observers at the source can distinguish the preparations. For the detector comparison they supply no further information.

## Why the last two rows matter

For the original sharp Z,L,R preparations, a positive matrix model with one density for the indistinguishable balanced mixtures forces [Z + L + R = 0](../../../choice/trine/quarter/PROOF.md). Thus the three positive frequencies must sum to 3/2 on any further preparation on that support. All four preparations above, each pooled with its opposite sign, reproduce the full balanced exterior distributions. Yet the last two give **5/4**. Holding the sharp calibration exact would require an error of at least 1/12 in at least one of those three frequencies.

This failure needs no discarded trials or special selection of a hidden instruction. Changing where the same three units enter suffices. The first two rows admit the earlier representation. Their signed means give coordinates $(z,x,y)=(-1/2,1/(2\sqrt3),\mp1/\sqrt3)$, with squared length 2/3. The remaining three signed means are $0,-1/4,-1/4$, as required. A common density for balanced preparations remains a physical hypothesis. The full family of controls rules it out for this choice of accessible records and calibrated effects.

## How to reproduce the source

1. F counts groups by receipts from P. Of F's two payees P and D, call the one immediately following the other on its cyclic doors U, and the other V. In groups 13–16 each misses once. Set the lag to three minus the gap from U's omission to V's modulo four. Compare whether U was paid in group j and V was paid that lag later. Encode agreements at j, j−2 and j−1 as bits of weight 1, 2 and 4. Call the result $v(j)$. Let r be the unique index in 15–18 with code 1.
2. Take eight codes at $j=r+20+9h$ for h from 0 to 7, with the [four-group correction](README.md#the-first-attempt) at h zero. The single grant follows the original sixth sample index by two groups. This leaves time for its last comparison. All new slow trials give **1,5,6,2,1,5,7,7**. These codes tell the three pairs whether to give matching or opposite answers.
3. P compares each S bit with the bit three turns later. Start 32 turns after the first S payment. For each of eight turns toggle the first sign for agreement. On the earlier unchanged slow branch this gives **11001111**, including the two final signs missed by continuing F's early four-cycle. On the new runs the same bits shift by P's measured advance. The lag was chosen using the earlier records.
4. For each code take the four U triples ending at groups 15–18. For a triple x,y,z use the three disagreements xy, yz, zx as the initial minus signs before the toggle. Each even triple occurs once because exactly one payment in four is missing. Apply the toggle from P. Reversing one sign prepares the opposite pole. Use the straight writer for all eight settings. The detector sees no dates or grant names.

## What this replaces

The earlier 256 releases supply all five sharp preparations. Use zero, two, four, six or eight units at F after 22 to give L, M, R, N or L again. Two at Y give N. For Z omit the sign toggle and give the single grant after the fourth sample instead. The remaining budget goes to F after 104. The [reader](read.py) compares each generated list against the old weighted lists only after constructing it. Leaving all eight samples free gives 24/32 positive L rather than certainty. Continuing F's early signs gives the same L count and changes Z from 8/32 to 16/32.

Even the extra [T test](../../../choice/trine/quarter/terminal/predict/README.md) can be prepared retrospectively. In the Z or R run let G be F's count at the single grant. Use every second group from G−22 through G−6, then every second group from G−5 through G+7. Use $v(j)$ with the **disagreement** at j−3 as the toggle. These sixteen dates give all T weights on 64 histories. With the same four orientations they give the predicted terminal counts **1/64 and 15/64**. This cadence was sought to recover T. Its crossover and the choice of how to write signs remain supplied.

The free control also checks a proposed correlation clock. In the original eight equally spaced samples the agreement bit alternates with its complement two samples later. Averaging over four origins gives centred covariances $1/4,0,-1/4$ at lags zero through two. A stationary self-adjoint transfer on this cadence requires the last number to be a squared norm. This rules out that interpretation of this bit and cadence. The driven classical cycle fits. No energy is extracted.
