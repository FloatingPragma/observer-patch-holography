# Two source readings by the 22nd credit

**2a · Three observers recover the ordered pair of source increments in all 247 releases, without a signal to end the assay.** They need only two entries on their own clocks, a count of receipts and a count of issues. They can discard the names of every paying neighbour. The smallest such panel has three observers on this survey. The [two-observer search](README.md) found just one pair capable of a perfect score on completed fresh books. Even that pair has five undecidable positive prefixes.

## The measurement

The two leads have 13 and 19 launch sites. After both captures and both work challenges the apparatus admits 85 probe grants together. Each observer below starts with one parked unit, has no entry during the flight or work challenges, and now gets one grant. At each listed fresh credit the observer writes how many issues it has made since admission.

| Observer | Credit numbers at which to report the issue count | Fresh credits actually reached |
| --- | --- | --- |
| 32674305 | 5, 7, 8, 10, 11, 13, 14, 19 | 23–27 |
| 32674313 | 10, 19, 20, 22 | 28–33 |
| 32674321 | 5, 10, 12, 13, 14, 16, 17 | 23–27 |

The reports form 180 different tuples. Each gives one answer for both sources in the calibrated three-valued reading (0, +1 or −1 modulo three). The [forward calculation](forward.py) builds the dictionary from the earlier 37 standards and the service rule. The [scorer](clock.py) then opens the [247 joint records](../within.json.gz). We selected the panel on this survey, so the perfect score is a finite reconstruction. Comparing the three records uses supplied enrollment in one exposure. The number 22 refers to local credits, with no synchronization of the three clocks.

**Why 19 samples?** On this particular trio, even taking all three counts at every credit up to 21 gives at most 235 correct answers out of 247 with equally weighted releases. Deleting any one of the 19 samples leaves at most 232 to 246 correct, depending on the deletion, even after recalibration.

There is also a global minimum within this trio's fixed sampling scheme. For each pair of trials with different answers, list the positions where the issue counts differ among all 23 + 28 + 23 universally reached credits. A sufficient schedule must hit every list, and that condition suffices because no two different answers can then agree. Discard duplicates and supersets to leave 65 lists. For an empty family the cost is zero. Otherwise choose one list and try each position in it, charging one plus the cost after removing every list containing that position. Taking the minimum gives 19. This argument allows later credits and any fixed choice of positions. It makes no claim about adaptive messages or other panels.

## Which timing changes matter?

Reversing receipt priority can scramble the [three-link reader](README.md). Here it leaves all counts invariant. In a half-service the receivers take a permuted list of incoming payments with no issue between them. This preserves all issue counts at their credit ordinals, and leaves holdings and next issuing doors unchanged for the next service. Induction covers the ordinary unmarked runs. Both [reversed trials](priority.json.gz) agree with the prediction.

In a [separate control](PLAN.md#three-observers-with-fixed-positive-deadlines) we advanced just the grant at 32674305, let it clear, then admitted the other 84 together. All eleven [new exposures](early.json.gz) preserved every directed payment total and changed the 19-number report. Ten reports had no entry in the dictionary. **One gave a wrong answer inside the dictionary.** For launches 32674326 and 32674332 the true pair (+1,+1) was read as (+1,0). Matching total dose or rejecting unfamiliar reports cannot certify the timing calibration.

The probe can read differences left by the two preparations. Neither the reports nor this clock bound follow either source increment onto an outgoing unit. The [assignment ambiguity](../README.md) survives. Run `python3 -IBS clock.py` for the dictionary, minimum and controls, and `python3 -IB early.py` to repeat the eleven timing changes on both collars.
