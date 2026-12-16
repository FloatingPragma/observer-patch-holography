# Can an electric position reading repair the conversion?

The [centroid comparison](README.md) assigns every charge
the mean of the corners at the receiving holder. It excludes
one joint conversion. Use a second reader defined before
measuring any of its charge responses. Change no generator,
rate, field gain or pulse speed convention.

## Which records enter the alternative?

Use the two signed pulse corners on each responding link.
Take the outward unit vector from their midpoint and
cross it with their oriented difference. Set the result
to zero on silent links. This tests the quarter turn
between directions along a boundary and directions
across it. Use unit conductance and no fitted gain.

Project these vectors on the voltage differences of
the active holders by least squares. Equivalently, for
a held pair sum the rotated vectors weighted by the
[measured gradient field](../remote/PROBE.md) in whole
charge units. Verify that equality by a separate pair
calculation. A common shift of the position origin
does not enter. Compare with the raw unrotated pulse
differences, which have zero divergence and should give
zero signal. Preserve the fraction of the rotated
response lost to closed currents.

## What will decide it?

Keep C from the signed pulse survey. At π/4 test the
same control line at both parks against E K = C.
Compare all three current components with the full
pulse tensor as well as its trace. A disagreement of
more than one percent in either trace or relative
Frobenius norm rejects this numerical comparison on
the control. Check a change of common frame and retain
the mismatches. Do not select a scale or axis using
the response. Distinguish a control result from a
bound on the active transverse field.

Check the full .218 band separately. A scalar
inequality ruling out E K = C is decisive there.
An interval containing equality leaves the conversion
unresolved. Include the same silent sites and the
same withheld half-rate test. Check whether these
positions and the pulse mesh really agree in extent.
A ratio on its own cannot establish that the charge
and pulse share a spatial ruler.
