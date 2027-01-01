# Two answers from a single observer's three receipts

[One earlier comparison](balance/README.md) adds four measured phase directions. On the specified preparations the complete range of balanced binary tests can now be calculated.

**2a · A physical limit on the second measurement.** Give a junction a quiet [three-pair source](../README.md). Ask about its reference sign Z and a phase-sensitive sign M. How much of both readings can the junction keep from **one release**, with no new source? On the ten tested pairs of preparations the exact answer is **half the contrast of each separate test**. Even pooling all the exterior readers cannot do better on this panel.

[Predictions](PLAN.md) · [New payment books](books.json.gz) · [Replay](verify.py) · [Proof](LIMIT.md) · [What changes with errors](ERRORS.md)

## What the junction sees

Use the [earlier timing preparations](../../../../two_returns/orbit/source/DETECTOR.md). Move one of three units from X to S. The experimenter translates P's and F's measured timing sequences into the same lists of 32 trials used before. There is no measured transmission from these source observers to the detector. The counts below apply separately at observer 1028 on a complete Level 4 sphere and at 32674306 on each of two bounded Level 202 collars.

| Units at S, X | Z alone | M alone | First answer positive | Second answer positive | Both positive |
|---|---:|---:|---:|---:|---:|
| 0, 3 | 8 | 12 | 12 | 14 | 5 |
| 1, 2 | 8 | 28 | 12 | 22 | 9 |

Each of the last three columns counts the **same 32 histories** for that row. The two earlier columns use separate detector settings. The reference probability stays fixed. The phase contrast falls from 16 to 8 positive answers per 32. Neither outcome is discarded.

## How to make both measurements

Start after straight writing, when the junction has received nothing. Grant two units to the first member of each of the first two pairs. Release ordinary service until quiet. The junction records two receipts and an issue. A mask 3 or 5 indicates plus and 7 indicates minus.

1. Look at the page for mask 3. If the junction itself wrote it on its first receipt, fund the first member of pair three. Otherwise fund the second member. The controller gives the selected member two units, then releases ordinary service again.
2. On receipt three multiply all three signs to get c. Call the sign of the second receipt b. On the first branch return (c,b). On the second return (b,c).

For example, on the Level 202 mounts, instruction 41 gives the local entries `3c 1b 38`. The first receipt carried mask 7, the second mask 3. The page names **32674311**, so 32674306 chooses the second member. The next receipt is `3d`. The signs are minus, plus, minus. Both answers are plus.

The first sign selects the setting. The second provides a fair answer for the other question. The four orientations of each split give the four earlier sign pairs once each. Thus the selector is fair for each split under this census. For signed means z and m of the separate tests the resulting joint law is

$$
P(A=a,B=b)=\frac{2+az+bm}{8},\qquad a,b\in\{-1,1\}.
$$

In particular the joint means are z/2 and m/2. This is a choice between two readings with an extra fair sign. A classical instruction list explains it. The intervention uses a supplied controller and the orientation census. The law writes the page itself. No independent coin, elapsed time or common clock enters.

**A control on authorship.** The initial run stopped at an incorrect check that all pages would stay empty during delivery. Empty receivers can write new pages. The final acquisition checks the first sign against the original page and records its author. In half the trials the page is the junction's, in a quarter it is a forwarded copy and in a quarter it is absent. If every copy counts as an original, the means become $(3z-1)/4$ and $(m+1)/4$. If the final pair always uses its first member, both become z/2. These two controls use the earlier direct histories, whose junction prefixes agree. The [replay](read.py) checks both identities for each preparation and its opposite.

## Scope and replay

The named readers get all exterior records after the quiet preparation. They cannot consult the 39 private preparation books, access a source clock or repeat the same hidden draw. The [limit](LIMIT.md) concerns this one-use instrument. The quantum description would permit a further positive question that these exterior readers provably cannot implement. This identifies an open premise in extending the measured questions to a full quantum effect domain.

Run `python3 -IBS test_joint_answers.py` here. The test replays 15,008 delivered payments in 192 histories, all 64 straight writer instructions on each mount, and checks the [earlier direct detector](../books.json.gz) and slow timing records. For native reproduction run `python3 -IBu acquire.py` in the [reference environment](../../../../two_returns/README.md#replay). Both frontier orders must agree on all books at both stops. The census reuses instructions with specified multiplicities. It supplies no independent preparation probabilities.
