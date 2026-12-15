# Which work belongs to the middle receiver?

**The sum alone cannot decide.** At count one the middle receiver
measures a negative loaded-minus-blank response to extra exposure
of its own contact. Extending that exposure to half of each incident
bridge gives a reading consistent with zero.

| Extra exposure | Count | Left response | Right response |
| --- | ---: | ---: | ---: |
| Middle contact | 1 | −.017005 to −.015901 | −.016818 to −.015714 |
| Middle with half bridges | 1 | −.000314 to .000790 | −.000472 to .000631 |
| Far contact | 308 | .039833 to .040937 | .039673 to .040777 |

Responses are phase units per extra count on the specified device.
The last line agrees with the independent [switch instruments](README.md).
Dividing by the excess or deficit is a further operation.

The motivation is the [regional ambiguity](https://github.com/FloatingPragma/observer-patch-holography/blob/b3e4b8abf432f80188ebe463724175671079cdf9/model/candidate_laws/reciprocal_seam_v4/openwave/row_26/pair_stress.md)
and [delay test](https://github.com/FloatingPragma/observer-patch-holography/blob/b3e4b8abf432f80188ebe463724175671079cdf9/model/candidate_laws/reciprocal_seam_v4/openwave/row_26/work_echo.md) for a registered alternating
colour marker. Those experiments distinguish a conserved total from
a local response to a change of exposure. Their [wave charge](https://github.com/FloatingPragma/observer-patch-holography/blob/b3e4b8abf432f80188ebe463724175671079cdf9/model/candidate_laws/reciprocal_seam_v4/openwave/row_26/pair_flux.md)
and the [electric charge](PROBE.md) here use different readers.
The argument below uses the simultaneous balanced guide alone.

## Two exposures

Use the same changing boundaries and transfer as for the
[receiver tests](README.md). Write Cᵢ for the signed contact
generator plus its branch fields, relative to the fields with
the tip empty. Write J for an active signed bridge after removing
its common scalar. One device operates Cᵢ only. The other operates

    Dᵢ = Cᵢ + (J_left + J_right)/2

with missing bridges counted as zero. Each bridge joins two
contacts. Thus adding the D readings over the six contacts gives
the same operator as adding all C readings and the bridge readings
separately. The complete guide subtracts a further common 6g.
This cancels from the differences. [Tests](test_balance.py)
compare the entire matrices.

On either half let b be the middle excess or deficit predicted by
the [clock](../matched_supply/ARRIVAL.md). It gives −mb for C
at the middle and 2mb for the sum of the two bridges. Hence D
gives zero even when C is resolved. The [forecast](plan.py) at
count one is about −.016273 for C. At count 308 the far C
prediction is .040297. Include the interval radii of the clock
prediction and half the bridge radius when using D.

## How to measure without summing meter prices

On fresh copies at the named stop compare j extra counts of the
specified operation with storage, for j from 1 to 128. The
storage arm carries the common fields and bridge scalar. Recombine
the two alternatives with a quarter turn, including every
accessory record. This controlled delay, its reference phase
and the half-strength setting are supplied. No trial requires
an intermediate record of the charge's position.

For a generator G and a prepared vector x the plus rate is
the squared norm of (x+i exp(−ijG)x)/2. Twice the rate minus one
gives the mean of sin(jG). The [reader](echo.py) takes only sign
counts, the number of comparisons and the declared bandwidth.
Use the [sine estimator](PROBE.md) at order m = 128. For a line
with magnitude at most L = 2.4 the integrated derivative error
is bounded by

    L (2 sin(L/2))^(2m) / binom(2m,m) < 6.0 × 10⁻⁸.

The replay checks the bandwidth on both occupied sectors for
every exposure. The largest numerical magnitude is below 2.363.
An independent exponential action checks the joint exposure
against the spectral replay. Use N = 2²⁹ independent draws at each
delay and setting. For the six comparisons allow twice the
approximation bound plus 2√(log(12/.01) Σwⱼ²/N)+10⁻⁸.
This count family has risk .01. Combine with the forecast and
meter risks by addition.

All six readings support the respective predictions. Interchanging
the two middle prescriptions fails on both halves. This identifies
the response to a named operation. It leaves open which operation,
if either, measures work against a proper metric variation.
