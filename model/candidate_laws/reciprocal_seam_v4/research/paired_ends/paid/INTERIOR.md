# What does a point inside the tetrahedron mean?

**2a · Two groups recover the same unlabelled mixture
of four boundary signals.** D,H,I predict all three
calibrated responses at C,E,F. The coordinates retain
the selected comparisons. A separate choice of signals
gives the same point and different quarter-turn readings.

[Stations and schedule](STATIONS.md) · [Reader](interior.py) ·
[Tests](test_surface.py)

## How do the receivers learn the coordinates?

Use the same nine holders, uniform preparations, electric
exterior and reading schedule as the station survey.
G sends to each tip. G can apply any one of the four
filter turns D,H,I,C at launch. These are supplied local
operations using the four port numbers. Each receiver
keeps its own turn. Calibrate all four pure settings on
each path. Use fresh copies and include every zero.

For a private lottery at G draw the setting independently
on each attempt. The unturned contrast on each path is
independent of the choice, so dividing by it commutes
with mixing. Write mⱼ for the squared-distance report
at receiver j, nᵢ for a calibrated unit direction and
wᵢ for its probability. Within the reader's model,

    mⱼ = Σ wᵢ ‖nᵢ−nⱼ‖² = 2−2 nⱼ·v,
    v = Σ wᵢ nᵢ,       Σ wᵢ = 1.

The four extreme directions lie on a two-sphere. Their
probability mixtures fill their three-dimensional convex
hull. A receiver can use the calibrated response columns
directly without knowing the nᵢ. With C as origin subtract
its column from each of the other three to form M.
Subtract it also from the received column to form b.
Solve Mx = b and append 1−Σx for C. Thus three real
coordinates suffice for these reports on this family.
Two cannot suffice if mixing is represented affinely,
since the three differences have rank three.

## What error is allowed?

Take seed 4077605829 and 2⁴⁸ synthetic draws per setting.
Count four pure and three unlabelled preparations, six
receivers, three turns and two sign components. Use the
[station bounds](STATIONS.md) with 252 frequencies and
error probability .01 for this experiment. For the
midpoint system let r be the Frobenius norm of the
entry radii of M and e the norm of the radii of b.
For the midpoint solution x a bound on the error norm is

    δ = (e+r‖x‖)/(σmin(M)−r).

Indeed the perturbed right side minus the perturbed
matrix times x has norm at most e+r‖x‖. Require a
positive denominator. The fourth weight costs √3 δ.
For a further receiver multiply the three weight
estimates by its three column differences and add its
C column. The forecast error is at most δ times the
norm of its difference row plus its largest calibration
radius, since the true weights form a probability vector.

## What does each panel recover?

The launch uses weights .1, .2, .3, .4 on D,H,I,C.
The readers receive only counts and calibration records.
The lower singular bounds are .24319 and .28195.
Each recovered weight has error allowance below .00045.

| Group | D | H | I | C |
| --- | ---: | ---: | ---: | ---: |
| D,H,I | .100007 | .199996 | .300008 | .399990 |
| C,E,F | .100001 | .199999 | .300000 | .399999 |

The D,H,I estimates and the second group's pure
calibrations predict the following reports. The
mixed readings at C,E,F enter only the comparison
and that group's own inversion.

| Receiver | Forecast | Measured |
| --- | ---: | ---: |
| C | 1.24153 to 1.24294 | 1.24222 to 1.24224 |
| E | 2.68898 to 2.68991 | 2.68943 to 2.68946 |
| F | 1.99956 to 2.00043 | 1.99998 to 2.00002 |

## What is lost in three coordinates?

The mean squared distance exceeds ‖v−nⱼ‖² by
1−‖v‖². Confusing the two fails all three predictions.
The reader localizes a distribution in a response
space. No detector has established a material position.

On an enlarged family let G mix H and C equally, or
I and E equally. Each pair is antipodal. Both give
v = 0 and all six mⱼ equal two within the count bounds.
The quarter-turn sign at H distinguishes them. The
linear term cancels, leaving the squared dot product
divided by three times the path gain of 1/4. The
predictions 1/12 and 1/60 give readings .08333335
and .01666672. The raw records retain this difference.

This construction explains agreement on a restricted
set of comparisons. It supplies neither an observer
choice of one universal dimension nor a relation
between this volume and optical clocks. A mass
measurement on the [charged guide](scatter/README.md)
uses a different instrument. No correspondence of
its spatial translations with these filters is assumed.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.interior --raw
~~~
