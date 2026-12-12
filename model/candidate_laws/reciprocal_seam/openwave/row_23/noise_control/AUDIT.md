# Independent check of the changing backgrounds

**Pass for the calibrated discrimination. OW-23 remains Partial, forecast 🚧.**
I replayed the acquisition on the mounted release, the reconstruction, the
independent impulse bounds, the four-listener catalogue calculation, all five
tests and [Lean identities](Recovery.lean) with warnings treated as errors.

As a separate check I used just the integer triples in [records.json](records.json).
For each arm take the complex number with real part twice its first reading
minus one, and imaginary part the last minus the middle reading, after
dividing the three by 10¹². The angle of the first number divided by the
second reproduces all 15 reported phases to within 10⁻¹² radian. Across the
three backgrounds, the largest spread for any one setting is below
1.92 × 10⁻¹² radian. In the reverse 25 to 1 comparison the angles are
+0.07146660 and +0.00987427. Their sign and magnitude differ from the
10 to 25 readings. The smallest reported mismatch on imposing a 5% gain
change exceeds 0.000152 radian. That exceeds the design tolerance of 0.00001.
These are arithmetic comparisons under the specified contrast, clock and
noise assumptions. The 1.83 × 10⁻⁷ bound compares fitted gains to each
bank's own anchor. Against the nominal 1/12 the largest numerical departure
is 1.94 × 10⁻⁷. The separate rational bound uses the stored sharp impulse
series, which the two-wait reconstruction does not receive.

The perturbations here are independent circular noise on resolved lines.
They cannot test a correlated source, a responding material medium or a
change of the physical core radius. The Level 202 listener comparison has
different preparations and a different chart. It identifies observers for a
future test and supplies no fringe data for that test. The one gain survives
the challenged masks and noise spectra. Running on a measured particle size
remains an open premise.
