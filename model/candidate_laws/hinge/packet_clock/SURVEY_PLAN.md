# Can arrival counts serve as ranges?

**2a and 2b · OPH-09 and OPH-10.** Use the free wave of [Hinge](../README.md) on Level 5. The final law remains open. This test extends the [axial reader](RANGE.md) and uses the [field recurrence](FIELD.md). Before any releases for this test we inspected the contact chart and the repair tree. The design supplies the apparatus and the class of observers. The receivers get no chart.

## Preparation

Use a regular disk of radius 40 about 4095 and [periodic frames](front.py) from pilots 14130210 and 14130211. Use seven sources in this order.

~~~text
4095 3419 3751 3675 3239 3163 3495
4092 3416 3749 3674 3236 3161 3494
~~~

Reverse just the indicated tree side joining the two homes in a column and let the law settle. Read the other six homes of the first row and also 4019, 4027, 3235, 3155, 3899 and 3891. The latter six lie off the axes of the chosen patch. In each series run a blank. Also run the seven reversals on the unaligned pilot signs of the second series. Preserve spurious readings. Repeat the integer wave independently on the same opening.

Each local instrument keeps every second sum of its three lanes, starting with the second. This choice of parity is supplied. Hand the reader only the stream of sums multiplied by an unknown constant signed gain. Require the same answer when it gets no absolute arrival number. Check a shift by one original triple as a control. The signal has to emerge from the single local record. No blank subtraction or comparison with another station enters that reading.

## Predictions before the runs

Apply the order-four filter with coefficients $1,-12,70,-972,6561$ from the axial experiment to the selected stream, most recent first. Require at least one preceding zero. From the first departure and the next two filtered sums form ratios $1,u,v$. On this choice of sites the field calculation predicts

$$
u=12n-6,\qquad v+12(u+12)-70=(n+1)(72n-30-16r),\qquad
r=\frac{a}{b+1}+\frac{b}{a+1}.
$$

Here $a,b$ are unordered nonnegative integer steps in two neighbouring directions of the triangular field, $a+b=n$. Reject impossible and ambiguous outputs. Use the first 28 triples for the reader. A front before the filter is ready can be missed. For the design, score only pairs with $3\le n\le6$. For a signal sent to any of the six extra listeners from the last four sources, report a prediction only when the anchor reconstruction places the link in that band. Check the criterion against the chart after scoring.

Compare two possibilities for a range. First allow any increasing calibration of the front index $n$, separately at each home, requiring reciprocal static distances. The six outer sources should have one short and one long reading. Their distances should fail to fit any flat space with at most three dimensions. Next use the squared range $n^2-ab$ from the leading two extra terms. Expect a rank-two spatial comparison and reciprocal readings. Retain the two-dimensional explanation whenever it predicts the data.

Use **only releases from the first three sources** to recover the positions of all listeners relative to that triangle. Use their reciprocal reports to check the anchor distances. Withhold all readings from the final four sources. Predict the ratio pair $(u,v)$ on every eligible withheld link. Count ties and refusals as misses on the certified band. Compare with what timing alone can distinguish. Repeat on the second preparation without tuning. This experiment supplies stationary emitters, a lattice sector, matched releases and a counting convention. It does not supply a proper clock, establish a universal signal speed or measure gravity.
