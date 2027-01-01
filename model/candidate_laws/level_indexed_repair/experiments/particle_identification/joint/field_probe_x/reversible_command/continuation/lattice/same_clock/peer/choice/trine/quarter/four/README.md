# A quarter turn with one source group’s books open

**2a and 2b · One complete Level 4 sphere and two bounded Level 202 placements.** Four groups each deliver one sign. The readers can compare their first receipts and inspect every payment in **one** of the groups. A change in relay order leaves the four reference signs unchanged on every matched trial. A second question distinguishes the intermediate preparation from a mixture of the two endpoints. A two-dimensional complex calibration describes every permitted comparison, even if a reader chooses the next question using an earlier answer.

**[Four groups are minimal](PROOF.md#why-four-groups-are-necessary-in-this-design)** for these five binary settings when any one group can show its records. With three groups an observer could separate two balanced preparations by at least 1/4. In the four-group apparatus opening a second group also makes two balanced preparations distinguishable.

The laboratory supplies the source, its frequencies and the access rules. A general origin of quantum probabilities in free repair remains open.

[Plan](PLAN.md) · [Signed books](books.json.gz) · [Proof and access conditions](PROOF.md) · [Seven calibration tests](CALIBRATION.md) · [Checking correlated writers](PANELS.md)

## What the observers do

Each group contains a [facing pair](../../README.md) U and V. A writer either pays before its first receipt or waits for that receipt. Its first two entries encode one sign. Two relay orders let V retain one or the other of two such signs. The U sign stays fixed. The laboratory supplies two units to the chosen member of each pair and releases ordinary service. Each selected outlet receives a single payment. Call masks 3 and 5 positive and mask 7 negative. Take the product of the four answers. These comparisons use local receipt numbers and later pooling. The instrument assumes no shared time unit.

| Placement | First outlets of A, U or V | B | C | D | Later reader of A |
|---|---|---|---|---|---|
| Level 4 | 5 or 516 | 15 or 48 | 23 or 1120 | 19 or 112 | 519 |
| 202 width 5 | 32676865 or 32670722 | 32670733 or 32670820 | 32935937 or 32671746 | 32671745 or 32671772 | 33358341 |
| 202 width 6 | 32676865 or 32670722 | 32670821 or 32670732 | 32670733 or 32670820 | 32670833 or 32676918 | 33358341 |

For example, on the bounded patches, both V writers at A pay during preparation. In the straight setting with V chosen, outlet 32670722 receives the selected sign. Nine more payments in a fixed order let **33358341 read that sign on receipt one and the other writer’s credit on receipt two**. That credit is 0 or 1 according to whether the writer issued before or after receiving. This is the extra reading that endangered the [earlier calibration](../letters/release/interface/REGISTRATION.md).

## One question holds still and another moves

Choose the indicated members in A, B, C, D order on separate copies. Reverse the four gates on the positive L preparation to obtain the intermediate reading M. Here are the positive fractions for the supplied census.

| Choice | L | Turned L | R | Equal mixture of L and R |
|---|---:|---:|---:|---:|
| Z · UUUU | 1/4 | 1/4 | 1/4 | 1/4 |
| L · VUUV | 1 | 5/8 | 1/4 | 5/8 |
| R · UVUV | 1/4 | 5/8 | 1 | 5/8 |
| M · UUVV | 5/8 | **1** | 5/8 | **5/8** |
| N · VVVV | 5/8 | 1/4 | 5/8 | 5/8 |

Each sharp pole has 256 equally counted instructions. The additional T preparation and its opposite have 512 each. These are exact frequencies of an enumerated apparatus. The laboratory does not draw a quantum outcome. It does choose how often to run each instruction.

## A calibration that could have failed

Mix each preparation equally with its opposite. The six resulting pools agree on **all** permitted experiments, including the writing order in one group. This premise matters. If another comparison separates the pools, a description need no longer identify them.

* Give A’s books to the observer. Any registration of one A writer and one exterior reader is included. Keep every other group’s preparation private. Across all twelve preparations and 108 choices of exposed group and readings, the [exact check](check.py) reproduces all 64 possible records per choice, including outcomes of weight zero.
* Open A and B together. A and B have different split status on **1/2** of balanced Z and **3/4** of balanced L. The later reader’s two A reports plus C’s two V instructions also give this comparison.
* Keep only one group open, but reuse the same additional binary order for both V instructions. The two readings at 33358341 alone now disagree on **1/4** of balanced Z and **3/8** of balanced L. With independent orders the disagreement is 1/2 for both.

The [proof](PROOF.md) explains why a model assigning identical classical probabilities over hidden alternatives to indistinguishable mixtures cannot fit these records. A classical apparatus retaining the actual private instructions fits them. The result gives a finite operational calibration on a specified set of experiments. Free phase evolution, its relation to an observer’s elapsed time and the source weights remain separate questions.

**Repeated trials.** A [one-deposit source and laboratory reader](stream/README.md) match all single trials and adjacent pairs. Across two marks a single outlet distinguishes balanced Z from balanced L.

## Evidence

[Native acquisition](acquire.py) runs 64 releases per placement with 44 preparation payments and 16 direct payments per release. The original [grants and retirements](../../device.py) apply in each group. The first 32 releases cover every local combination of the three orders, gate and first payer at each position. A further 32 test mixed settings and joint delivery. The [reader](read.py) independently reconstructs every payment and each additional clock report. Through the direct receipts no payment leaves its group. The native local answers therefore compose exactly for the other instructions. The larger counts above come from this finite product calculation, with no claim of thousands of independent runs.

Run `python3 -IBS check.py` and `python3 -IBS calibrate.py` here. With NumPy and a C compiler, `python3 -IB acquire.py` repeats all three placements and compares the uncompressed bytes.
