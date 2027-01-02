# Three paid paths predict the two pulse trains

**2a and 2b · OW-03 and OW-30.** On complete Level 0 opening 1744, three chains of payments from 32 to 18 end at the *same receipt* when both sources are absent. With A present the second chain ends two receipts later on that contact. With B present the third does. These displacements add in the paired trial. Comparing receipt identities alone predicts the later pulses and the saving on a separate job. The calibration fails when the appointment at 32 changes.

## What the observers compare

Use the [six-receipt experiment](../../rhythm/frequency/local/README.md). Keep the two grants at 32, the two finite reserves and the indicated reading intervals. At 32 find a receipt from 21 immediately followed by an issue to 21. Starting at that issue, follow each path. Use the first payment on the required link at or after the current posting. Match each issue to its receipt by ordinal. The observers compare their signed pages afterwards. These are real payments, with no added test messages.

| Path | Workers |
|---|---|
| Reference | 32 21 22 13 2 7 8 25 26 17 18 |
| A | 32 21 22 13 14 29 34 23 12 15 10 1 4 17 18 |
| B | 32 25 8 7 2 13 22 21 6 9 4 17 18 |

Let $a,b$ mark whether each terminal receipt from 17 differs from the reference. On 18’s book the displacements are exactly $2a,2b$ receipts **from 17** and $6a,6b$ **issues by 18**. The next reference comes four of those receipts and twelve issues later. No report from 0 or 11 enters the reader. Both remain in the experiment.

Take the reference as zero on 18’s issue count. Once all three receipts are in, predict every pulse in issues 7 through 30. Use the existing detector on the direct reports from 11. A predicts 8 and 20, B predicts 14 and 26. Include exactly the indicated sets. The later job from 26 needs $2-a-b$ extra bids for at least three receipts each at 13 and 16 after the usual restoration.

## Scope and controls

The design was retrospective. For a reproducible selection use the first normal-priority start at posting 264 of 32 with reserves 300 each, blank or one donor at threshold 12. Among 98 simple paid paths of at most 14 links avoiding 0 and 11 and ending via 17, there are 34 different triples of terminal ordinals across blank, B and A. Exactly one triple allows both separate two-receipt shifts. Choose the shortest then lexicographically first of its 26 reference paths. Each shifted path is unique. The design choices, including the launch condition, were informed by the first panel.

* All 400 starts in 100 releases at 32 receipts 131–154 pass. Keeping the routes and moving the start to just after the next receipt breaks 144 displacement predictions.
* Applying those same routes to the [separate timing panel](../../rhythm/frequency/local/BOTH.md) at receipts 77–88 plus $6k$ gives 576 matches in 288 releases. The shift breaks 176. Where the stored report prefix ends early, count 11’s receipts through each matching issue to 18 on the full signed pages. This reproduces the stored prefix exactly. The counts include overlapping tests on reused archives.
* At receipts 77–82 plus $6k$ of the [setting controls](../../rhythm/frequency/local/README.md#what-does-a-local-intervention-change), all 48 two-grant cases pass. Of the 96 runs with zero or one grant at 32, 48 have no launch in the window and 48 give incorrect displacements. In 12 B-only runs with one grant, **all three paths end together yet 18 records pulses at 14 and 26**.

The two-source pulse train is exactly the sum of two half-cycle-separated trains. The odd harmonics cancel and even ones add, since shifting six issues in a twelve-issue cycle multiplies Fourier coefficient $m$ by $(-1)^m$. This explains a doubled repetition rate without requiring a second excitation energy. The measurement fixes a relative phase in local counts. It leaves delivery waits, physical path lengths and dispersion open. Classical routing still fits. No particle mass, wave speed or Euclidean transfer spectrum follows.

Run `python3 -IBS read.py --full` here for all comparisons, restorations and bid searches. Omit `--full` for the signed-page comparisons alone.
