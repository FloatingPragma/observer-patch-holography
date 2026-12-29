# Would a sixth observer agree with the geometry of the first five?

On two bounded Level 202 patches, five observers' paid work distances admit a three-dimensional hyperbolic geometry. Their measured distances also admit a spherical geometry if the five points can surround the sphere. A sixth observer, chosen by position in Z's door list before pricing, distinguishes both fits. The six observers' fifteen exact work distances do not fit any single Euclidean, spherical or hyperbolic three-space with the ordinary shortest-geodesic distance. This tests the work ruler on these patches. More general spatial descriptions, including varying curvature, remain possible.

### What the sixth observer measured

Keep W, its three neighbours and Z in their original order. After Z receives its date report, enroll Z's first new outgoing neighbour. Each observer independently spends 96 grants on a fresh copy of that cut. The two ends of every surveyed door verify the same payments. The ten old pair comparisons reproduce the signed books of the [first survey](../README.md). The five new comparisons bring the total to fifteen. The six source histories yield two distinct post-report matrices per collar and a common pre-report control. One count below is a change of 1/288 in squared work distance. It is the reading's granularity.

Calibrate on the first five observers. In three dimensions four independent anchors fix the inner products of Z and its new neighbour. They therefore predict their mutual inner product. The Z-to-neighbour comparison was reserved. The table gives the necessary squared distance on the hyperbolic branch.

| Patch width | Z's date | Fitted hyperbolic curvature in work units | Predicted count interval | Measured count |
|---|---|---:|---:|---:|
| 3 | Before report | −37.7320 | 161–162 | 196 |
| 3 | (1,1) | −37.4997 | 51–52 | 195 |
| 3 | (1,2) | −37.6056 | 186–187 | 195 |
| 5 | Before report | −36.3950 | 83–84 | 196 |
| 5 | (1,1) | −36.6336 | 138–139 | 195 |
| 5 | (1,2) | −35.7820 | 161–162 | 198 |

For a sphere, the four-anchor prediction would require the cosine of a real separation angle to exceed one in all six cases. The sixth observer's four anchor distances already fail a separate unit-norm test on each fitted branch.

### What a less precise ruler could see

Two explicit hyperbolic charts with curvature −36 illustrate the size of an approximate fit. The six positions on each patch were fitted to the pre-report prices once and held fixed for both dates. For all fifteen distances, the maximum absolute error after reporting is less than **12 and 7 counts** on width 3 for dates (1,1) and (1,2), and **10 and 8 counts** on width 5. These are certified upper bounds for particular charts. The minimal tolerance allowing a fit can be smaller. Inferring spatial curvature from a person's measurements would require a physical length standard and its measured precision.

### How the curvature check works

For trial curvature K the unit-radius Gram entries are cos(√K d) on the sphere and cosh(√(−K) d) on the hyperboloid. Five points in either model have a Gram matrix of rank at most four. The flat, centered Gram matrix has rank four and therefore already excludes Euclidean 3D. For negative curvature the first five's determinant has exactly one root away from zero. Its power series in −K has one sign change, with the sign of the entire tail certified by bounding the largest exponential against all of the opposing terms. For positive curvature exact polynomial and remainder bounds isolate every root on the allowed shortest-arc interval. The required matrix signatures verify the five-point fits. On the spherical branch a positive linear dependence excludes a common open hemisphere.

At those roots a nonzero mixed determinant, using rows for the first five and columns for the four anchors and the sixth, tests the held pair. All displayed intervals use outward rounding. The three-space tests assume a common simply connected space form or a patch whose distances agree with that model. They do not test distances that wrap around a quotient, a four-dimensional space-time interval or an Einstein equation.

Run `python3 -ISB read.py` for the [record and interval checks](read.py), including the [global curvature certificate](curvature.py). Run `python3 -IB acquire.py` in the simulator environment to reproduce the [archived survey](books.json.gz). [Experimental plan](PLAN.md)
