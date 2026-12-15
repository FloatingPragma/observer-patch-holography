# Does the two-radius colour survey respond to the source?

**The original receiver is one contact too early.** The colour survey recovers two tetrahedra with quiet neighbours. Varying the G,H correlation while keeping their individual distributions fixed gives exactly the same C readings at 11. The next CD contact carries a change to C. At both stops the old launch fails the test of a point when the colour background changes.

[Five settings and counts](rim_shift.json) · [Propagation](rim_shift.py) · [Replay tests](test_rim_shift.py) · [Second receiver](rim_receivers.md) · [Refocus at twelve](rim_refocus.md)

## 2a · Freeze the launch before varying the source

Use A through I and the contact sequence of the [registered nine-holder trial](spot_metric.md). The archival input is the Level 202 `level202-r3000` registration, SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are calculated follow-ups. Here all nine colours carry charge +1 in thirds, with the compensating exterior nine at H. Electrical phases are common. Use the same local exchange and count continuing writes including waits. Supply fresh matched preparations, the sign questions and reception times.

Rebuild the two-radius launch from the [observer-motion focus](spot_counts.md). Require the central reading at both cuts. Give each of the four other launches radius .02 at cut 1 and .04 at cut 6 in the same bearing. The bearings in an orthonormal frame are \((\pm1,\pm1,\pm1)/\sqrt3\) with positive sign product. Solve the pilot for the two sets of weights, normalize the complex launch and round real and imaginary components in units of \(2^{-42}\). All 50 integers in the receipt match the shared two-radius program (SHA-256 `9653fa7f8377ac0d54a0820bf230c5af9eedfd9f3c9a9fe57639a99a4d212685`). Use the normalized transmitted amplitudes on **both** polarizations in equal superposition.

Start with the common blank colour, called 0 here. Compare that quiet preparation with the [invariant GH lottery](relay_entropy.md) with initial odd probability p=1/6,1/3 or 1/2. The first change replaces the background. **Only comparisons within the three lotteries keep the local G and H marginals fixed.** The active colours 1 and 2 are the signal and reference in this local basis. They are also available to the lottery. Propagate all colour alternatives, including multiple occurrences of the signal colour.

On separate copies C 1549354378 counts the sum polarization minus the difference polarization, assigning zero mean to misses. Call the mean b. Reverse the signal phase at station i at the question cut for mean \(b_i\). Read \(w_i=(1-b_i/b)/2\) for A,B,C,D,F. The [second-receiver test](rim_receivers.md) checks sign additivity and an independent implementation with randomized masks. For C against an independent copy read \(Q=w^TDw\) with D the calibrated matrix of squared station ranges. A point requires Q=0. Compare different launches by the same bilinear product.

## What reached C

| Question cut | C reads | Greatest absolute sign change from p=1/6 to 1/2 | Self squares with quiet GH | Self squares with the three lotteries |
|---|---|---:|---:|---:|
| 1 | 11 | <5 × 10⁻¹⁷ | within 2 × 10⁻¹² of 0 | .626 to .972 |
| 6 | 11 | <5 × 10⁻¹⁷ | within 2 × 10⁻¹² of 0 | .077 to .737 |
| 1 | 12 | .014701 | 1.019 to 1.236 | 1.085 to 1.245 |

On the quiet survey at 11, volume increases eightfold and total face area fourfold as intended by the two launch settings within each program. At 11 the backward contact set at cut 6 is ABCDF. Tracing farther back reaches G through DG at 3. It misses H. A fixed single-site G distribution therefore gives exactly equal signs across the lotteries. The remaining differences in the first two rows are roundoff. C at 12 receives from D after the return through DG at 8. A source response is then possible and the first-cut comparison resolves one.

**2b · Why the apparent volume is unsafe.** Feeding the cut-1 weights at reception 12 into the old chart gives a tetrahedron whose volume falls from \(2.72\times10^{-6}\) to \(2.07\times10^{-6}\) as p rises. Its centre fails the self test, as do all four vertices. With [D as the second receiver](rim_receivers.md), a change of the incoming D treatment can even remove a sign reversal. The measurements expose a changing instrument response. The [recalibrated trial](rim_refocus.md) tests whether a volume change remains on points that stay focused.
