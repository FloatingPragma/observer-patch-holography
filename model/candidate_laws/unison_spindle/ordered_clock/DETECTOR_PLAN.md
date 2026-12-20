# Can another analyser locate some of the motion?

Follow up the single complete hand in B37 to A41 in
[the ordered experiment](README.md). Spindle, report
numbers from zero, controlled preparation 1110. The final
law remains open. Use the same clean Collider and both
deliveries to 0 and 319. This is a separate instrument.

## 1 · What is changed?

Keep every transaction and field setting. The hand reset
at 66 after B37 sees three pulse comparisons and crosses to
78 at B38. It is read and reset at the following close.
Keep all other advances. Compare its ordinary advance at
66 with removing that advance and giving the same hand a
different angle just after B38. Use the calibrated
[settings](detector.json), chosen after the station experiment
using the delivered contacts, the ordinary forecast and the
stopped forecast. The selected late angle must lie inside
one ordinary turn and reproduce the ordinary probability.
Run this alternative through settlement with the original
analyser and stream 638. Index 288 must reproduce the
original Spindle files. This is a prediction conditional
on the selected preparation and detector draws.

## 2a · What could distinguish the placements?

At this one reading use a triplet ray perpendicular to
the invariant axis and to the prediction with no free turn.
Any rotation generated only after B38 leaves this projection
zero in the ideal calibration. Use a probability allowance
of one in a million for a false positive at that setting.
This allowance is a detector assumption. The ordinary
opening gives a forecast near 0.01754. Make 256 fresh
Spindle preparations with this analyser and 32 more with
the late turn and this analyser. Use streams 641000 plus
the index, 0 to 255 for ordinary timing and 256 to 287 for
late timing. Replay every settlement byte for byte. Verify
the shared histories, triggers and signs against the
[forecast](detector.py) before counting. Keep all outcomes.

For each timing report a two-sided exact binomial interval
at error 0.005. Require the early lower limit to exceed
the allowance and the late control to give zero positives.
Test the forecasts against the same intervals. A zero
count alone cannot certify the allowance.

## 2b · What does the reading time?

State the bound on motion before or at the last comparison
under the calibrated detector, the Spindle free generator,
and unchanged operations through B38. A rotation only after
B38 cannot imitate it by changing the rate. Changing earlier
pulses, the preparation, the analyser or the generator can
change the result. It supplies no duration conversion.
