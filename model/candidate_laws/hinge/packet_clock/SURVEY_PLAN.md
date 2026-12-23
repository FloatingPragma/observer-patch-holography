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

## Follow-up after the single-source survey

The two periodic preparations gave 72 correct reserved ratio pairs in total. The six off-axis sites see seven distinct squared ranges if we include the two distances too short for the single-source reader. No multiple-source openings have been tried in this test. Test the finite [surface panel](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L165) identities separately from the metric rank.

Give each off-axis observer **only its own ten filtered sums** ending at its even triples 10 through 28. Here the instrument knows which sample is which and uses its original gain. Take the seven measured single-side responses in order on 14130210 as the rows of its calibration D. Test for rank seven, a right inverse and the earliest sufficient prefix. Freeze the inverse. The design predicts the single responses should span all simultaneous combinations by linearity. Two sources arrive first at triple 24. Test whether reading 24 alone after the earlier samples can resolve them. Check for exact ambiguity of continuous weights separately from ambiguity of the discrete settings. Home 4095 is a control for the loss of direction. Omit its own source from the interpretation of a remote response.

On seed 14130212 run every subset of the seven reversals, including the blank. Test the six readers separately. Recover the seven coefficients, check the unused columns and predict all ten sums at each other observer. Compare against the controller and against first receipts after prediction. Also check the effect of deleting each individual sample. Report the two-dimensional Gram rank separately even if all surface identities pass.

For an out-of-family test use each of the six off-axis stations as an extra transmitter in turn, reversing its own tree side alone. If a reader accepts an impostor within the seven-source span, test the other five readers and the restriction to actual subsets. The law and disk are unchanged. Keep all failures. The time labels here are local sample positions. Distinct preparations do not make a trajectory.

## Follow-up with three overlapping rings

On 14130212 all 128 subsets transferred, but **all 36** single-home span checks on the six outside releases also passed. Eight returned binary coefficients. Check how often a second, third or later listener can disprove the identification. Keep the same six listeners. For these six outside releases find every pair that could still agree on the same seven weights. Include all twelve possible single sources on the other two rings in the new check.

The further question is whether the planar result was imposed by choosing $n^2-ab$. On seed 14130213 repeat the 28-triple test with each of nineteen homes as a single transmitter and all the rest as receivers. Reverse the unique incident tree side. The [first run](survey.json) already measured some pairs. The geometry calculation predicts three sets of six sites, in the order below, around 4095.

~~~text
3419 3751 3675 3239 3163 3495
3963 3747 4027 3235 3899 3491
3955 3667 4019 3155 3891 3411
~~~

Feed the geometric test only equality of the two ratios, reciprocal correspondence, the above order and refusals. Allow an unknown positive distance per class. Do not prescribe its monotonicity, additivity or injectivity. Test the predicted coincidences that would force any static Euclidean fit in at most three dimensions to be planar, including the comparison of the last two rings across the common bisector. Keep the distinction between an equal reading and the assumption of an equal range. Compare with the [independent formula](ranging.py) after solving the constraints. The last two rings test whether a putative third coordinate could have been hidden by the axial preparation.

Keep all ten filtered sums for each of the six listeners. Count ranks for every subset of these listeners on the full nineteen-source calibration. Look for disjoint panels with right inverses. If they exist, freeze the first disjoint pair in order of increasing panel size and then station order. Test each side on the opposite side's **ten original filtered sums per home**. If they do not, keep the rank obstruction and test which panels can resolve the sources.

Use 14130214 for a new blank, the nineteen cyclic shifts of the subset at indices 0, 1, 4, 9, 15 in the displayed order with 4095 first, and the full set. Run four additional controls, each one reversal at a home outside the nineteen. Take the four lowest home numbers in the doubled lattice at triangular step count four with an incident tree side. Choose the lowest neighbour in the tree. These choices precede any nineteen-source calibration. Test each of the six homes against the seven-source calibration as well. Report false agreements. Replaying a second panel checks the surface premise. The spatial rank, clock and physical field require separate tests.

## Blind ordering and predictions on the missing links

On pilot 14130213 the nineteen-site table had 270 directed classifications, excluding self, and 72 refusals. Every three of the six listeners could reconstruct all nineteen arbitrary coefficients. Two additional tests now follow from those results.

* Remove the ordering of the rings. Use only a shuffled table of opaque class labels and refusals. Discover the centre and the three cycles from their incidence. Search both orientations, all registrations of the second and third cycles and their interchange. Require agreement of **every** accepted reconstruction on all squared distances, including the 72 missing entries, in units where the radius of the six-member radial class is three. Give no distances, chart positions or ratio values to this search.
* Predict an independent quantity on the withheld links. On pilot 14130215 repeat all nineteen single repairs. Before those releases predict all ten filtered sums from the recovered squared distances by propagating the even scalar recurrence on the triangular lattice. Use no measured detector amplitudes, fitted launch times or neighbour identities. The distance determines the response up to one sign on this domain. Check each vector up to that sign, including self. Preserve the 72 earlier refusals as their own test group. The predictor uses the paired sample convention and the calibration to raw integers. For a separate trial on the new releases give the single-home ratio reader both alternating subsequences without parity labels. Withhold the first word on half the directed links. Count every ambiguous reading and retain the original protocol.

For the panel comparison, check which pairs admit ambiguous **binary** settings even with all ten samples. A right inverse concerns arbitrary real weights. A discrete ambiguity requires two actual allowed choices. Solve for differences in the seven- and nineteen-site families separately.

## Recheck the false identifications

The equality test with opaque labels predicted all 72 missing profiles up to sign. Check this again with every ratio admitted directly after a preceding zero, before applying the lattice formula. Four pairs of listeners admit differences between binary settings on the nineteen sources. On 14130217 use a regular patch of radius 42 and run both settings of each recorded ambiguity through arrival 30. Compare their complete filtered even sums. Inspect the separate lanes and odd readings independently. The cancellation should persist on the sums when one extra pair of packets is delivered. Changing a single word of the recorded stream after delivery serves as a detection control. This follow-up tests the specific reported pairs.
