# Collision check at a fourth speed

Use [the 200-holder wiring](step.json) with neutral upper reports, active contacts only on the path. The first seven calculated launches already give the receiver rates for three speeds and a split control. The collision formula, the choice of training inputs and the tolerance below were set after seeing those seven. The fourth speed is new.

Freeze d = .58, 78 sweeps (390 aligned continuing counts), centre positions 46 and 100 and the existing spectral width .034. Fit the slope and intercept of r(d) against d² using only the compact launches at d = .4 and 1. Exclude the stationary clock reading, the compact launch at .7 and all single and split controls from this fit.

* For the compact preparation predict target and probe shifts of −1.79308 and +1.25078 links and normalized fringe −.77143 + .63632 i. Require both shifts within .04 links and the normalized fringe within .04 in complex modulus.
* For a changed preparation of two separate singles at 84 and 116, compare with the product phase −.50686 + .86203 i. Require a smaller absolute distance to the product phase than to the compact prediction. Require a ratio of shifts giving q above 5, outside the single compact family.
* Count every terminal event. Preserve failed predictions. The tolerances test this finite apparatus and are independent of a laboratory shot budget.

The stationary comparison tests the transferred interpretation, subject to the specified mode family. A frequency relative to a uniform preparation and a physical rest energy require a separate identification.

## Fifth speed after the bandwidth correction

The [decoder](decode_passage.py) above uses the central spectral labels. Its order estimate 1.986412 and stationary phase 1.865520 show a systematic offset against the separate clock. After this discrepancy and the fourth-speed results were known, average the outgoing phase using the stated pulse widths and the single-probe Jacobian. Keep the same two training speeds and use both real and imaginary parts of the **unnormalized** fringe for the check. The fit itself uses only the phases.

At d = .86, 78 sweeps, the [new forecast](bandwidth.py) is −.99525638 + .01065405 i. Require a complex distance below .002 at the ideal recorded rates and a smaller error than the original monochromatic prediction at this setting. Retain the original fit and any failures. All other launch settings and the compact target remain unchanged.
