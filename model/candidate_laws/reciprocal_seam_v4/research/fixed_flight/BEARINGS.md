# Can bearing counts predict a rest reading?

**The peak and runner-up rates predict the compensated
price in units of the speed coefficient.** Measure one
arrival at a time on fresh copies. Let P be the highest of
the twelve excesses on the equal home and tip outputs.
Let Q be the second highest including ties. Use

    z/g = 1 − √(Q/P).

The [port calculation](../port_motion/ORDER.md) gives squared
overlap (1+nᵢ·nⱼ)/2 for the two bearing rays. A sharp input
filtered to the lowest pair therefore gives the peak and
five equally bright neighbours with Q/P = (1+1/√5)/2.
Their common amplitude ratio c gives the largest eigenvalue
5c of the signed adjacency. The outer exchange averages
over five neighbours at gain g. The compensated lower line
has price g−g c. Applying the same spatial transfer to every
bearing multiplies P and Q by the same probability. Hence
that probability cancels. No observer needs the value of c
or any charged clock as an input to this inverse.

## Test on different source settings

Use both sides at drops 0 and 162. Rotate the source from
bearing zero to bearing five or three respectively using
the [charged routes](../port_crossings/transport.py).
Keep the aligned comparison and the sum flag. With the
bridges at full strength, read the twelve excesses at the
fourth link after three counts. Use 2³⁶ synthetic trials
per marginal. Allow the [arrival error](arrival.py) plus
10⁻⁵ per excess for contamination. Apply the rule to the two
largest readings. Multiply by the independent colour speed
interval. Reject an unresolved peak or a nonpositive Q.

Keep both charged motion and the stationary price out of
this forecast. Check the motion comparison at count two,
the stationary donor delay and the calibrated work. Require
all three to agree with the forecast on each side.

**Changed law.** Repeat with half the exchange strength
on every charged bearing contact, leaving the bridges,
colour transit, alphabet, route phases and original source
intact. The ratio of bearing counts survives this change.
The inverse then assigns twice the actual price. Require
the same prediction to miss all three readings and the
halved prediction to agree. The comparison tests equality
of the angular and bridge rates on this contact family.

## What did the independent comparisons report?

| Receiver contact gain | Predicted by equal rates | Motion | Stationary phase | Work |
| --- | ---: | ---: | ---: | ---: |
| Full | .11606 to .11852 | .11485 to .11963 | .11424 to .12030 | .11720 to .11740 |
| Half | .11604 to .11847 | .05665 to .06062 | .05583 to .06201 | .05858 to .05871 |

These are enclosing intervals across the four preparations
for each gain. The [test](test_bearings.py) compares each
preparation separately. At half strength the halved forecast
agrees in all cases. The work meter calibrates the charged
gain separately by running one isolated contact edge for
five counts and reading its transfer probability. The
neutral transit readings also enter the motion estimate.
The [implementation](bearings.py) uses separate draws for
the charged motion, delay and work. These are checks on a
shared calibrated construction.

Each of the two order statistics changes by at most the
largest individual rate error, including ties. Evaluate
the extreme ratios at opposite interval ends and multiply
by the positive speed interval. Use separate error families
as in the [arrival](ARRIVAL.md) and [motion](READING.md)
tests. The charge is angularly filtered before the release.
No inference about an arbitrary unfiltered stock follows.
