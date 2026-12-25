# Can an observer receive a correlation without either of its two bits?

**Janus Crossing, 1, 2a and 2b.** Janus is the reference candidate. The final law remains open. This test extends the [counter experiment](FREE.md). The choices below came from a search on the response equations. The earlier toggle bank was already available. Use new bookings for calibration and testing.

## 1 · Keep every difference counter fixed

Take the 80-home chart and zero opening. Put $d=C+e_3$ as in the toggle bank. In the other arm add the mask 166064215997666033664, bit zero first. Verify that this change lies in the stationary space of the counter. Verify identical difference values at 74, 76, 13 and 16 and their neighbours, identical changes everywhere. Test the calculation against every release. Compare with freezing the interaction at its initial difference while keeping the observed counter dynamics.

## 2a · Calibrate the readers

In each arm vary the first launch $a$ and set the second to $a+d$ by exclusive or. Calibrate with the 80 unit launches in address order. Use seeds beginning at 14624000 and 14625000 respectively. Give each reader only its own replies and the replies it received by each entry. Count position zero at launch. Readers may also compare books with each other. Give them the chart, order of the calibration addresses, correspondence of the entries and the arm. Keep all pages for the entropy comparison.

Use the first product and, from the word after launch, the three relative request signs of each recorded word to solve for the parity of bits 74 and 76. Test both individual bits too. Use homes 13 and 16 separately and pooled. Determine the first prefix that suffices. For each failed final parity test, each last prefix before success and both pooled final individual-bit tests, find a change of launch that reverses the requested bit or parity and keeps the available journal unchanged. Check actual book equality with matched draws as a calculation on the law. This control uses the first calibration seed of each arm.

## 2b · Predictions and controls

We expect only the pooled reading to recover the parity in the first arm, at position 10. In the second arm the pooled reading should first recover it at 8 and both individual readers at 10. Neither pooled final reading should recover either individual bit. The frozen calculation should miss the separate successes.

Test the calibrated answers on 32 fresh releases per arm starting at seeds 14626000 and 14627000. For index $i=0,\ldots,31$ use the low 80 bits of the unsigned big-endian SHA-256 digest of the ASCII text `Crossing contrast i`, replacing $i$ with its decimal digits. Replace bits 74 and 76 with bits 0 and 1 of $i$, respectively. The same masks go to both arms, with fresh Janus draws. Withhold the index, seed, launch and all other homes' books. Check the two senders' actual products against each recovery. Replay the authored streams in the Collider.

**Counter control.** In each channel of each receiving home, count the oblique turns of the retained signed direction starting immediately after the final launch page and ending with the last reply in the prefix. At the two pooling thresholds and at position 10 in both arms compare the counts with the prediction of five turns per two entries per channel. Use simultaneous 95% Hoeffding intervals for the twelve mean readings under independent draws. This tests an angular measure of local work. No elapsed time calibration is supplied.

**Entropy.** Separately take an ideal ensemble in which all launch bits are fair and only the agreement rate of 74 and 76 varies. Use correlation $1/2-t$ near zero. Predict the first derivative of the Shannon entropy of the complete receiver journals and their mutual information. Compare the direction of the change in each arm. Check the angular score of the retained directions separately from the whole transcript. This calculation must account for the original requests and both reply signs, including every copy. A response to an imposed correlation requires an independent physical interpretation before it can enter a gravity inference.
