# Which collar signs can the primary repair select?

On the Level 202 face camera, the two owners of each birth can keep their individual preparation signs private. With the **original single/extreme mask** and every enrolled strict/quiet result visible, the two named births of the original aperture have independent fair collar signs. The two cofacial births give the same four equal probabilities. Other pairs on the same camera give perfect agreement or perfect disagreement, with both individual signs fair. These are exact conditional preparation probabilities. The archive supplies one signed record on each birth. [Counts and named components](mask.json) · [Native primary guard](../../../../coupled/coupled_run.cpp)

## What the owners condition on

Freeze the mutually admitted contacts and their order at each owner. Each owner reports whether its original stock was single or extreme. An extreme was either vacant (bit 0) or double (bit 1). At each admitted contact the two owners report the guard bit. They keep the sign, the exact charge, the work record and any other outcome that might distinguish vacancy from double outside this conditioning record. The ordinary seven equally weighted preparation slots per owner give independent, fair signs conditional on the original mask when the comparison schedule is fixed independently of those signs. The calculation uses that preparation law on the archived wiring. A numerical seed in the deposit identifies one realization. The probability calculation does not average over seeds conditional on the output of a particular pseudorandom generator.

An unconsumed extreme keeps its original sign. A strict comparison consumes the two opposite extremes and leaves two singles. A quiet comparison has no effect. Construct a graph whose vertices are the originally extreme owners. Scan the mutually enrolled contacts in their local order. When both stocks are still extreme, draw an edge labelled 0 for quiet and 1 for strict. The edge label is the XOR of their original signs. Mark both ends of a strict edge consumed. A contact with a single cannot distinguish the other stock's sign. Disjoint enrolled contacts commute in this calculation.

Choose a root in each connected component. Each owner’s sign equals its root sign plus the XOR of edge labels along a path to the owner, modulo two. A parity disagreement around a cycle rules out the transcript. For a consistent graph every choice of root signs reproduces the whole guard sequence by induction over the contacts. This proves necessity and sufficiency, including isolated extremes. For $k$ connected components there are exactly $2^k$ sharp-sign completions. Their stock-slot multiplicities agree because the five choices on each original single are independent of every sign. Each root bit is consequently fair and independent of the other roots.

The same conclusion holds for any chosen collection of original extreme signs and their XOR parities. The comparison is an affine binary map of the root bits. Every supported outcome has the same number of preimages, the size of the kernel of its linear part. The reference surprisal is therefore constant on this support. Its mean has zero contrast for every support-preserving reweighting, and the Shannon entropy is stationary to first order at the selected reference. A weight placed outside that support changes the conditioning experiment. This finite implication applies to the specified collar comparisons at a fixed mask. Summing over unread masks can change the relative weights. Proper area, volume and the ordinary stress normalization require their own measurements.

## Readings on the face camera

Use the radius-3,000 chart of release `20261203-electric-seams-v1`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each number below is a native address offset. Bit 1 places the double at the first named end. For the census each birth is oriented from the smaller address to the larger. The cofacial pair keeps the orientation of its registered electrical comparison. [Verified public manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) · [Face camera](https://ldc.floatingpragma.ai/LSS/data/player-electric/face.json)

| Selection | Two oriented births | Relative weights 00, 01, 10, 11 | Archived word |
| --- | --- | --- | --- |
| Original | 1597173462→1597173463, 1597173417→1597173422 | 1, 1, 1, 1 | 00 |
| Cofacial | 1597173373→1597173375, 1597173374→1597173369 | 1, 1, 1, 1 | 01 |
| First forced agreement by address | 1597158625→1597158627, 1597158630→1597158631 | 1, 0, 0, 1 | 00 |
| First forced disagreement by address | 1597150737→1597150914, 1597150742→1597150748 | 0, 1, 1, 0 | 01 |

Across 10,210 camera owners, 428 births have both receipts inside the camera and a closed component for their sign constraints. A component qualifies when every live extreme-to-extreme contact has both endpoints inside. A quiet contact after consumption can cross the camera boundary without passing a sign constraint. Among these births, 404 components contain one birth and 12 contain two. Of 91,378 distinct birth pairs, **91,366 are independent, eight are forced equal and four forced opposite**. This boundary convention concerns the sharp orientation reader. A reader requiring every subsequent material contact at both ends has a different field of view.

For each displayed control, a second implementation varies every sign in the named components, replays the ordinary strict guard on all their incident enrolled contacts and returns the counts in the table. The other endpoints supply the archived pre-loads on the common transcript. The first two comparisons inspect 16 and 32 assignments, respectively. Their finite references are uniform even though the archive recorded different words. A commissioned three-quarters agreement source can be read on those births with its separately supplied reference. [Primary receipts and comparison apertures](../../../row_19/TWO_COLLAR_SOURCE.md) · [Held electrical source](../../../row_19/COFACIAL_WORK.md)

## Independent check on complete spheres

On four complete spheres in the same electric release, all owners compare the mask and guard outcomes, and each incident pair has two copies of the enrolled contact. Forward replay from the archived sharp stocks recovers every enrolled pre-load and final settled stock. The sign decoder uses only the masks, contacts and guard bits. The table counts all unordered distinct birth pairs with each birth oriented by increasing address.

| Native owners | Enrolled contacts | Extreme owners | Independent sign bits | Births | Independent pairs | Forced equal | Forced opposite |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 105 | 24 | 15 | 3 | 3 | 0 | 0 |
| 320 | 411 | 97 | 59 | 20 | 188 | 0 | 2 |
| 1,280 | 1,671 | 361 | 249 | 61 | 1,830 | 0 | 0 |
| 5,120 | 6,789 | 1,431 | 1,020 | 218 | 23,651 | 1 | 1 |

The receipt binds each sphere’s run manifest, seed, NPZ digest and primary-row digest. All four use seed 2026120113. Their sizes and enrollment differ. An exhaustive four-site test compares the predicted support and weights with every sharp assignment, each of 24 contact orders and every possible guard word, including infeasible words. [Replay and input verification](mask.py) · [Exhaustive forward checks](test_mask.py)

From the repository root, supply the public face camera as a local file.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.mask --camera /path/to/face.json --verify
python -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.test_mask
```
