# Which observations should count together?

**2a and 2b · A3, OPH-15 and OW-26 calibration.** Observer 58 funds a release. At 38 and 33, observers record who last paid whom. Later they buy complete turns on copies of the settled network. **Weighting each report by 58's net expenditure reproduces all fourteen contact frequencies predicted by the purchases.** Giving equal weight to entrances, or counting only issues at 58, misses. The two observers infer different work volumes on this preparation.

[Signed feeder books and purchases](work.gz) · [Core books](../doors.gz) · [Exact checks](read.py) · [Acquisition](acquire.py) · [Identification and controls](IDENTIFY.md) · [Law](../../../../SPEC.md)

[Recover the tree from two counts](CUT.md) · [A single gap tests an extra home](CUT.md#one-more-comparison-rules-out-the-extra-home) · [Predict all the payments below 33](SHARP.md)

## The source comparison

Use the [extended release and clearance check](../README.md) on level-indexed repair v0.1. The final law has not been found. Keep the thirteen working homes including 1, the four feeding homes $58\to43\to46\to45\to56$ and collector 136. Use Level 2, seed 1492, one resident per working and feeding home, blank labels and 14,000,000 extra units at 58. All seventeen homes stay connected for the later work test.

Take each issue by 45 to 56. On 45's own book find the last earlier receipt from 46. Match that receipt by directed ordinal to the issue at 46. There find the last earlier receipt from 43. Repeat to obtain the issue at 58. This **marks** an issue on 58's own book. The registration uses comparisons after delivery. An isolated 58 need not know in advance which issues will be marked.

Compare consecutive marks, including the first and excluding the second. Start with 45's 4,096th payment to 56. At the cleared cut before the next entrance, read the thirteen last numbered doors. Let $A=1$ if 56 last paid 45. This is precisely a return from the intervening trip, checked against 45's actual receipts. The three middle columns count receipts from farther up the line on each successive pair of local marks.

| $A$ | Trips | At 45 from 46 | At 46 from 43 | At 43 from 58 | Issues at 58 | Receipts at 58 | Net spent |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 172,814 | 3 | 8 | 21 | 63 | 8 | **55** |
| 1 | 111,583 | 2 | 5 | 13 | 39 | 5 | **34** |

Each entry holds separately on every trip of its kind, under either receipt priority. These are comparisons of signed counts. They require no common elapsed time or choice of a scheduler clock.

## Why it works

A legal list specifies one last door at each worker, with no two workers pointing at one another. On this tree that excludes every directed cycle. Number the collector doors separately. A length-$k$ feeding chain has $D_k$ legal lists with its near end free. Start with $D_0=1,D_1=3$. Adding a new near home gives three choices for each old list, except that one choice is forbidden whenever the old near home points into the new one. There are $D_{k-2}$ such exceptions. Hence
$$
D_k=3D_{k-1}-D_{k-2},\qquad
\#\text{extensions}=D_k-A D_{k-1}.
$$
For lengths one through four these pairs are **(3,2), (8,5), (21,13), (55,34)**. The first three pairs are observable on the three intermediate books. The final pair is observable as net expenditure on the original source book.

Every legal thirteen-home list occurs once in this cycle. Thus counting source units spent gives exactly the **marginal on these thirteen homes** of uniform counting on all legal seventeen-home lists. This says nothing about uniform sampling of the four feeder reports themselves. Suppress 1 as well. If $B=1$ when 64 last paid 1, there are $3-B$ compatible doors at 1. On each of the 108,990 original lists the measured weight is therefore
$$
m=(55-21A)(3-B),\qquad N=\sum m=13{,}298{,}592.
$$
These counts are deterministic on this window. The [identification test](IDENTIFY.md) asks how much of this distribution the two centres can check and what happens if a different source clock is used.

## Independent work test

On separate copies of the same settled release grant positive amounts only at 38 and 33 and clear. Read turns of three issues. If every hand returns to its starting door, every worker sends one payment to each of its three doors per turn. Its net grant is three times its turns less the turns of adjacent workers. For a passive branch its turns per parent turn are therefore
$$
r=\frac1{3-\sum r_{\rm children}},
$$
with a collector contributing zero. At 38 the outer branches 37 and 35 give $1/3,144/329$. At 33 branches 0 and 96 give $3/8,55/141$. For $u,v$ turns at the two centres the required grants are
$$
g_{38}=(2200/987)u-v,\qquad g_{33}=(2521/1128)v-u .
$$
A nonzero restored purchase requires positive turns at both centres by connectivity. Integer turns at the four neighbours require multiples of 987 and 1,128 respectively. The sum of the grants increases with each turn count. The first row thus buys the smallest total restored purchase with funding confined to the centres. The books check actual settlement, each door and each matched payment.

| Grants at 38, 33 | Turns at 38, 33 | Returns from 37, 35 to 38 | Returns from 0, 96 to 33 |
|---|---|---|---|
| 1,072 and 1,534 | 987 and 1,128 | 329 and 432 | 423 and 440 |
| 3,272 and 547 | 1,974 and 1,128 | 658 and 864 | 423 and 440 |

Remove one unit at 38 in the first purchase and 38 and 37 each advance two extra doors modulo three. Remove one at 33 instead and 33 and 0 do. Every other hand restores. Grants, contacts and the rule for reading work are apparatus inputs. The turn counts and returns are outputs.

## From work to the two surveys

For each centre take the two ratios above and the ratio obtained by combining the other centre's pair by the same branch rule. In order the three neighbours are **37, 35, 33** at 38 and **0, 96, 38** at 33. The [work response to differences](../../../../experiments/tidal_shape/reply_area/three/README.md#from-two-books-to-six-predictions) is
$$
G_{ij}=\delta_{ij}r_i+\frac{(1-r_i)(1-r_j)}{3-\sum r_i}.
$$
Mark a contact when either endpoint last paid the other. A legal seventeen-home list is a spanning tree directed to the collector. By the [incidence determinant argument](../../loop/PATHS.md#path-counts-including-mixed-minors), the probability of marking every contact in a subset equals its principal minor of $G$ under uniform counting. These events use only the retained reports. The measured source marginal therefore suffices. Here are both the work predictions multiplied by $N$ and the counts read directly from the signed books. Each pair agrees exactly.

| Centre | First | Second | Third | First two | First and third | Last two | All three |
|---|---:|---:|---:|---:|---:|---:|---:|
| 38 | 7,750,500 | 8,180,937 | 8,229,465 | 4,179,075 | 4,227,603 | 4,658,040 | 2,202,408 |
| 33 | 7,895,097 | 7,956,960 | 8,229,465 | 4,118,235 | 4,390,740 | 4,452,603 | 2,178,648 |

The central link is observed from both ends. The fourteen entries need not be independent. For $V=\det G$ and $Q$ the sum of its two-contact minors, $NQ$ is 13,064,718 at 38 and 12,961,578 at 33. The centre's legal doors are equiprobable given the neighbours because changing one legal centre door preserves both flags and every other report. Thus the [conditional entropy identity](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md#which-comparison-transfers) holds at both centres,
$$
H=\ln3-\ln(3/2)Q+\ln(9/8)V.
$$
The work ellipsoids have volumes proportional to $\sqrt V$. The last column **excludes equal volumes** on the intact purchase. The [selection at 64](../README.md#what-64-can-predict) recovers the earlier equal-volume comparison on a different sample. Physical volume, a proper clock and the response of a freely moving body remain open.

## Replay

Run `python3 -IBS ../read.py`, `python3 -IBS ../pulses.py` and `python3 -IBS read.py` from this directory. The last check also [forecasts both surveys using only the book at 38](IDENTIFY.md#one-observer-checks-both-surveys) given the two possible layouts and the purchase protocol. In the reference environment `python3 -IB acquire.py` regenerates the data, tests both traversals for each priority and compares decompressed bytes. The first four streams per priority complete the digests in the original archive. Each purchase records its two grants and the seventeen appended streams in the original site order.
