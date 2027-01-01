# Two neighbours read both detector answers

**2a and 2b · Two bounded Level 202 mountings.** W (32670721) can recover A from the N credit marks it receives. Comparing its own book with P (33363969) also recovers B. Together they predict which neighbour a third reader Z (33358343) will pay next after each funded clearance. The [reader](answers.py) uses the [short tour](../records.json.gz) for calibration. The [long tour](../later.json.gz) checks transfer to longer histories. The earlier records informed the design.

## What W learns

Starting at N credit two, split the delivered marks into intervals of 14 N receipts. Keep offsets 1 through 7 including repeats. Read the answer when the next larger mark arrives, at offset 8, 9 or 10. The 24 resulting lists each give one A. Cutting off at six leaves two ambiguous lists. W needs no donor labels or stopping signals. The first N issue after clearance is through door (1−A) modulo three in all 2,304 long-tour comparisons per mount.

W cannot always recover B. From the commissioned start, WZ then NP and WP then NZ give identical W entries and N marks relative to the start. The first reports are (1,2) and (1,0). Both finish at (0,0) with identical paid totals on every contact. See intervals 639–640 and 828–829. Those intervals occur at different dates. Replaying either pair from the same starting books removes the date difference. The two choices leave the same hands and holdings for an identical ordinary continuation.

## One question to P

Each reader counts its own issues from door 2 after commissioning. Include W’s ready door at each retained mark. Of 51 possible lists, 25 already determine both answers. For each of the other 26, two possibilities remain.

N pays P, Z, W cyclically. Match W’s receipt number i after commissioning with P’s number i+1. At the first matched position where the two possibilities predict different P doors, ask whether P was ready at the first proposed door. This comparison uses one yes/no answer for 1,440 of 2,305 reports per long tour. It assumes the readers can compare books. It supplies no physical message carrying P’s answer to W.

## A check at Z

The recovered pair predicts Z’s next issue after the cut. At H=1, Z points to buyer 33358340 for (0,0), (1,2) and (2,0), and to N otherwise. All **2,304** comparisons per mount agree, including 768 buyer payments. [Reversing P’s answers](answers.py#L238) leaves A intact but misses 992 payments at Z. Each used receipt at W or P precedes [a signed return to N and another payment from N to Z](answers.py#L225) before the scored issue. Buyer counts locate the cuts only for scoring.

Run `python3 -IBS answers.py`. The detector correlations at 28 N receipts are 49/256 and 1/256. These are readings of the same driven experiment. They still admit the [classical diffusion explanation](../../MODES.md).
