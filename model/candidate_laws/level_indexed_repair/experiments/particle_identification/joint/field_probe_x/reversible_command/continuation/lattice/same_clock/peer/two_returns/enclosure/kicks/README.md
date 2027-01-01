# Compare a phase twice on the same local word

**2a and 2b · A proposed probe on the second [pilot release](../pilot.json.gz).** Each of four observers repeats a short payment sequence. Compare the probe's two readings by division. A fixed phase shift caused by that sequence cancels, even if different observers give the probe different shifts. **One observer, X, can test the two clocks alone.** Using two observers shortens the test's required phase multiples.

These comparisons were selected after reading the books. The [replay](read.py) verifies all 19,116 deliveries, the two passive registrations and the conditional durations. The books contain no transported phase probe. P 1728332 counts payments from H 1728345. Use the [pilot grants and fitted dates](../TIMING.md#use-the-outward-mark-and-compare-the-outgoing-payments), including the leaf date correction. H registers X and Y on separate copies with identical payment histories.

## The two-observer test

Each number after a letter counts operations from one. In each row divide the first response by the second. Times in the two right columns are in the proposed slots, in the same order as the intervals.

| Observer | Word | Intervals | 17 slots | 19 slots |
|---|---|---|---|---|
| S 1728335 | 40 | 61–62 and 195–196 | 4, 3½ | 5, 4 |
| F 1727667 | 501 | 20–22 and 74–76 | 5, 3½ | 6, 4 |
| X 1728330 | 3132303 | 9–15 and 45–51 | 136, 135½ | 152, 151 |
| Y 1727670 | 30 | 37–38 and 13–14 | 2, ½ | 3, 1 |

Write δ for the fitted correction, from ½ to 1. The duration differences at S and X equal δ. At F and Y they equal 1 + δ. Let u,v,x,y be the respective unit complex ratios. A passive transition with the same rate and orientation across observers predicts

$$x=u,\qquad y=v,\qquad v=u^3\ (17),\qquad v=u^2\ (19).$$

For example, at 17 the F difference of 1½ is three times the S difference. X and Y provide checks on different intervals. With complex error at most ε in each unit reading, each ratio has error at most 2ε. The measured cubic and square residuals are bounded by 8ε and 6ε respectively under their hypotheses. They cannot both pass if the measured u is farther than 14ε from one. Whole turns can still hide the difference.

## X alone

Use the same word 3132303 again. X57–63 spans eight periods and X21–27 spans seven. Their outward H counts are 67–75 and 27–34. All four dates have the same phase s. Their ratio of responses z measures one period T. With x from the table the two predictions are **z = x³⁴ at 17** and **z = x¹⁹ at 19**. Only stability at X is needed. The large powers cost precision. At the same error bound the respective residuals can reach 70ε and 40ε. They are disjoint if the measured fifteenth power of x is farther than 110ε from one.

Both tests assume a repeatable multiplicative phase shift for each identical local word, independent of surrounding operations, delivered marks and probe phase. A shift varying with context could mimic a duration difference. A reader advancing only on identical payment words gives unit ratios and passes both tests without distinguishing them.

## Why the spans are fixed

Use the [interpolated family](../TIMING.md#every-intermediate-ratio-also-fits) with period T = 15 + 4δ, flight d = 4 and P phases r,s,t on codes 3,4,5. In particular s − r = 1. Every endpoint follows from specified dates and actual transfers, without choosing dates for any unconstrained operations.

* **S.** P140 → S61 and S62 → X21. P424 → S195 and S196 → X69. Each P issue has phase 1 at the outward count of its leaf receipt. The leaf phases are s and s − δ. Subtract 1 and two flights from each.
* **F.** P21 → F20 and F22 → Y7. P83 → F74 and F76 → Y25. The P phases are zero and the leaf phases s and r − δ. Subtract two flights. No date for F21 or F75 enters.
* **X.** The outward counts are 11–19 and 51–59. Only X45 has phase s + δ. The other endpoints have phase s.
* **Y.** Y37 and Y13 have phases r − δ and s at counts 24 and 8. Y38 → F114 and Y14 → F41. Two operations later at F, P129 and P46 supply code 5 at the next count from phase zero. Thus each Y issue is the P launch date minus F's 3-to-5 span, fixed here at δ + t − r. The flights cancel.

For the differences at S and F, even repeating each route's total travel cost suffices given the endpoint dates. Y needs the two 3-to-5 spans to agree and the difference of the incoming delivery times to repeat. The X test needs only the assigned leaf dates. None of these assumptions follows from matching the words.

Run `python3 -IBS read.py` here. The result gives the four pairs at each endpoint of the family in **half-slots**.
