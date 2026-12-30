# Do the two clock readings survive additional witnesses?

**2a and 2b.** Run level-indexed repair v0.1. The final law remains open. Use the delayed [train](../README.md) with its unmarked opening and no purchases. F is 62737, R is 62742, P is 63112 and B is 62832. Keep the existing clocks, F counting P and R counting F. B also counts F. Compare contacts by direction and ordinal. Keep the complete local order through settlement. Supply no scheduler dates.

## Calibration already inspected

On the original radius 52 traffic, the two additional books 63116 and 63119 complete a return path from R through 62739 to P and then F. In window 55 the order of the two like-numbered ticks reverses at 265 and reverses back at 268. Look for an affine clock contradiction with an exact path certificate. Compare with the 17 original books alone. Repeat for window 59 separately. Do not extrapolate the window 55 contradiction to the second window.

In those twelve unmarked runs F has paid B exactly n−1 times when it receives its nth pilot payment. By then it has paid R either n−1 or n times. A correction chosen on these runs gives F date n in the first case and n+1/2 in the second. Use n+1/4 at R and n+3/4 at B. The fractions only specify order.

## Predictions before collecting further tails

Use traffic radii 48, 56 and 60, both standard windows per radius and both service orders as paired in the [transfer](../transfer.py). Use spacings 2, 4 and 6 on the full, first-two and blank trains. Compare against the earlier transfer prefixes after erasing marks. Record all 54 settled continuations, including failures. Collapse no copies for the path checks. Keep identical launches distinct from independent evidence.

1. Test the one-bit prescription above unchanged. Count departures from the two outgoing-count conditions as well as actual order violations. Test the original equal-rate half-period prescription on the same records.
2. As a fallback use every F pilot receipt in its actual gap between successive F payments to R or B. R and B still read n+1/4 and n+3/4. Within each gap, take the midpoint of the remaining interval for every further pilot receipt. The opening gap starts at 3/4. Predict that this causal prescription always respects the order, even after including every other working register. Test the underlying premise that F pays R and B alternately starting with R.
3. For an independent check select the two full gap-6 preparations at radius 60, one per window. Verify ordered extensions against every working book. Also test the original short full train in both windows. Keep the first two receipt clocks and the correction distinct from proper times. Neither interpolation nor a shared order establishes the duration of a payment.
