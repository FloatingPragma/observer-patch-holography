# Can one home measure a bearing?

**2a and 2b · OPH-09, OPH-10 and OPH-11.** The [range survey](SURVEY.md) recovers a plane under specified range assumptions. The [four ambiguities](range_aliases.json) show that the incoming lanes carry additional information. Test whether it follows from that same plane. This is the ordinary wave after the actual repair of [Hinge](../README.md). The final law remains open.

## Predictions before the new runs

Use the [nineteen source sides](rings.py) at Level 5. Prepare the regular disk of radius 42 with the earlier periodic frame procedure and run each release through thirty triples. Apply the [range filter](SURVEY.md) to the three even lane streams separately. This gives eleven filtered triples. Keep the odd streams separate. Use the local repair and wave one corner and home at a time and verify all deliveries by the array implementation.

For time measured in pairs of local triples, write $z$ for the formal series variable, $T$ for the six triangular shifts, and $T_i$ for one adjacent pair of shifts per lane. A unit deposit in the selected half of the patch should give, in the alternating sign frame, the raw lane series

$$
\frac{1-9z+(51+16T-24T_i)z^2-243z^3}
 {1-12z+(102+16T)z^2-972z^3+6561z^4}.
$$

Apply the range filter to this series. The [derivation](BEARINGS.md) predicts a second reading. On a regular path of triangular step count $n\ge3$ let $a,b$ count the steps in two adjacent directions. Use just the first three filtered triples starting at the first departure after a zero. The two sum ratios already give $n$ and the unordered pair. If the directions use different lanes the leading fractions should be $a/n,b/n$. If they share one lane the next lane minus the preceding lane two paired samples later, divided by the first total, should be $16(a/(b+1)-b/(a+1))$. This should give the displacement up to the apparatus frame, independently of a common nonzero gain and initial index. The earlier unclassified short directions remain outside the test of this reader.

## Which records enter each test?

1. Use seed 14130218 to recover the range table from opaque equality labels with station order shuffled by 14130219. Recover axial coordinates from the centre and two adjacent members of the six-member orbit. The predictor receives no screen coordinates or physical orientation. Use exactly these three source rows to calibrate the lanes at every receiver. Compare the two partitions of six bearings into three adjacent pairs, all lane permutations, and the three nonconstant parity characters of the lattice modulo two. Allow only one partition and character for the patch, with independent lane permutations at individual homes. Retain every solution. Use no other lane data in calibration.
2. On 14130220 with a fresh pilot, keep an independent relabelling of each receiver's lanes fixed between calibration and test. Run all nineteen single repairs. Test every signed filtered lane including the previously unreadable short links and self responses. Score the sixteen reserved rows separately. Predict neither the labels nor the packet data from a second simulation. Check each local bearing independently against the displacement from anonymous ranges. The bearing reader gets no station list or range table. Repeat with both possible parities and a common signed gain. Record ties and refusals. Compare with swapping two received lanes after calibration and with summing all three.
3. Revisit the four [binary ambiguities](blind_ranges.json). For both members of each pair on 14130221 add the predicted signed columns and compare every filtered lane at the two affected listeners. If a planar calculation accounts for those differences retain the planar explanation. This tests a directional response of a prepared instrument. A different geometric sector, proper clock or source coupling requires separate evidence.
