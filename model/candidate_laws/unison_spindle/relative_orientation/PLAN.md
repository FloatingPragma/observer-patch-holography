# Can an oriented loop be read without trusting the electric phase?

**Question 2a.** On Unison Spindle and matched Loom, can the two delivered complex traces resolve circulation beyond an arbitrary common central turn? A surface orientation can already give an odd signal. This test cannot establish a normal direction, calibrated elapsed time or a particle. The final law remains open.

## 1 · Substrate

Use both [separation panels](../separated_charge/README.md) with their existing file and receipt pins. Homes 0 and 319 receive the reports. Keep all 192 and 64 Level 2 pairs separately and require complete agreement of all ordinary records in each pair. The two sets have been used for other measurements. This plan precedes the invariant scores. Keep every ring at every active report through 52, as in the earlier hand test. Report the first report separately and pool reports 2 through 52 as the main comparison on each panel. Do not select contacts or stop by their answers.

## 2a · Observer measurements

For oriented triplet and doublet traces $a,b$ use the phase of $a^3 b^2$. A central turn multiplies the traces by $e^{i\theta/3},e^{-i\theta/2}$ at each reading. Traversal reversal conjugates both. Use $s$ equal to the sine of the invariant phase. Test whether signals have zero such sine, allowing arbitrary central turns, amplitudes and signs. Condition on the measured magnitudes, on inputs and on the transaction history. The detector errors are the declared independent circular normals with variance three per real component. Actual phase answers remain withheld from the forecast.

Use the [independent decoder](../../unison_loom/reader.py) with opening contrasts and transfers to predict both noiseless traces $A,B$. The expected value of $s$ conditional on the measured magnitudes is
$$
 m=\sin\arg(A^3 B^2)
 \frac{I_3(|a A|/3)}{I_0(|a A|/3)}
 \frac{I_2(|b B|/3)}{I_0(|b B|/3)}.
$$
Set the expectation to zero for a zero trace and fail the run for a nonfinite value. Use the same score with both predicted traces cyclically shifted one address down the sorted list within each corner degree at each report, wrapping around. Also reverse both predictions as a control.

For each panel and window compute $\sum(2ms-\log\cosh(2ms))$. Require at least $\log(1000)$ for evidence against the reflection-symmetric null. For the native forecast require $|\sum m(s-m)|\le\sqrt{2\log(2000)\sum m^2}$. Require both controls to fall below the evidence threshold to attribute a detection to the predicted orientations. Include the same quantities for failed or inconclusive comparisons. Bound the total risk over four native null tests and four native calibration tests by 0.008 in the stated observation model. The shifted and reversed comparisons are additional vetoes. They use the same observations.

## 2b · Shared evidence

Both readers must recover identical inputs and outcomes. They see the same layout. Reports ordered by active version label comparisons, without an interpretation in seconds. A successful forecast could still come from the surface equations alone. Separate the handedness of a loop from the relative depth of two independently located targets.
