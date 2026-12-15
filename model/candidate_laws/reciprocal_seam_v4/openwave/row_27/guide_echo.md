# Is the change in a returned signal a common travel delay?

**C can detect an intervention by B or D on its own clock. Two colours first respond at the same write. The subsequent changes rule out a common time-invariant propagation filter as the sole cause, even with a separate complex gain for each colour.** This is a calibrated signal comparison. Neither the first return nor a change of phase alone determines a proper range.

[A ratio that cancels the preparation](echo_ratio.md) · [Measured quadratures](guide_echo.json) · [Calculation](guide_echo.py) · [Full replay](test_guide_echo.py) · [Rim events](../row_26/rim_clock.md) · [Required volume measurement](../row_26/cap_stationarity.md)

## 2a · C sends and reads, a neighbour marks passage

Use the [seven holders](../row_26/seven_flow.md) from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Use one mark 2 among six 1s with charge +1 in units of a third throughout and the exterior fixed at G. For each trial use a fresh copy of the same [half-quiet reference and X/7,Y/7 variations](../row_26/cap_budget.md). Count local continuing writes, including waits, from the matched release. The alternative launch at six lets the same initial copy evolve one write before probing. Each variation is measured from its two allowed endpoints ±1/32. The local phases, matched clocks and repeated preparations are supplied.

At C choose k=1 or 2, and rotate k to c|k⟩ ± s|3⟩ using a previously unused colour 3. Choose (c,s)=(0,1) or (3/5,4/5). For k=2 this retags the single mark. For k=1 a tag accompanies the original mark on the rotated arm. Both operations leave the electric response unchanged. At the first encounter m of C with the chosen neighbour after launch, that neighbour applies +1 or −1 on 3 immediately after the exchange. Nobody asks whether 3 is there. At a specified later count C scores ±1 on the two rays (|k⟩ ± z|3⟩)/√2, zero on the unused answer. Use z=1 and i on different trials to make a complex reading.

Take the difference of the two launch signs divided by 4s, then the difference of the two neighbour signs divided by two. Call the resulting complex reading L(c). The contrast isolates passage through that neighbour. To see the finite calibration, write J=|3⟩⟨k| at C and P=J†J. The untagged arm starts with I+(c−1)P and the tagged arm with ±sJ. The two quadratures compare the two arms linearly after propagation. Thus L(c) is affine in c. The normalized weak response

    H = (5 L(3/5) − 2 L(0))/3

is an exact extrapolation from finite settings. No measurement at vanishing launch amplitude is used. The [independent test](test_guide_echo.py) simulates all 2,187 colour words and the actual pulse and measurement signs. The receipt stores the affine coefficients L(0), H at all nine stops, including the misses, in units 1/(7·2²⁰).

## What C records

| Launch | Neighbour phase | First change in C's readout | Elapsed C writes | Next distinct C sample |
|---|---|---:|---:|---:|
| C5 | D6 | 10 | 5 | 13 |
| C5 | B9 | 13 | 8 | 14 |
| C6 | B9 | 13 | 7 | 14 |
| C6 | D10 | 14 | 8 | 17 |

The intervention contrast is zero on every write from m through m+3. At m+4 it is nonzero. The count before any possible change is fixed by the schedule of the same contact. For example at C5 with D6 the first response H, multiplied by seven, is

| Colour | Reference | X derivative | Y derivative |
|---|---|---|---|
| 1 | (79+3i)/64 | (4−i)/16 | −1/16 |
| 2 | (4+i)/32 | (−5+5i)/16 | (1+i)/16 |

The same samples at corresponding **active visits** recur for C6 with B9, including the two later visits checked in the receipt. C's recorded waits distinguish the histories. A timing rule that discards them would assign equal durations to different write intervals.

## Why even allowing gain changes fails

Use Hₖ(j) at j writes after first return. Test a common causal convolution D(j) acting on each reference waveform as the preparation changes. Set D to the identity at the reference. Allow an arbitrary nonzero scalar complex gain for each colour, changing with preparation and constant over each trace. A pure common change of delay with fixed pulse shapes is one case in this discrete model.

Normalize by Hₖ(0). If the first normalized sample that can change is j=l, the earlier filter coefficients D(j)/D(0) vanish for 0<j<l by triangular substitution. At l the normalized sample must change by the same complex number D(l)/D(0) for both colours. The signed difference

    Z = H₁(l)/H₁(0) − H₂(l)/H₂(0)

therefore has zero derivative. Here l=1 for B and l=3 for D. The two intervening D readings just repeat Hₖ(0). In the X,Y plane the actual determinant of the derivatives of (Re Z, Im Z) is

* −34856481/166015625 for C5–D6 and C6–B9,
* −417170194199/304964880200 for C5–B9 and C6–D10.

Both are nonzero. Every nonzero direction has some first-order discrepancy on these ideal records. The [test](test_guide_echo.py) also checks a constructed shared filter with unequal gains, which gives determinant zero. Sampling once per four-write sweep gives a separate failure for a filter at that cadence. With finite counting errors the ratios require both first amplitudes resolved away from zero and the propagated determinant interval to exclude zero.

This excludes one way to extract an independent travel time. It leaves probe-specific interactions, time-dependent propagation and a common geometric contribution mixed with either. It supplies no independent shell area, comparison between a massive clock and light or inverse-square reading. The spatial test still needs a calibrated propagation observable or a theorem fixing the equivalent response from other measurements.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.guide_echo"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_guide_echo"
~~~
