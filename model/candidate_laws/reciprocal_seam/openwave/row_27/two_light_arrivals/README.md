# Can the same spacetime also carry two first light arrivals?

Observer 0 sends a mark to writer 1597151106 at local versions 0 and 7. The receiving versions are 1 and 8. The [marked-front experiment](../marked_front/README.md) reads two signed responses at these appointments in a commissioned electric field. Suppose, as a stronger test, that both receptions must be the first signals that could reach this receiver along any path in the effective spacetime. There is a common curved vacuum domain satisfying this requirement, all 71,631 recorded order comparisons and all 32 calibrated elapsed intervals of the four observers. A flat domain also satisfies them. [Finite checks](readings.json)

## Two specified null comparisons

Use the same 379 events and rank time step T=9/8 as in the [four-history construction](../../row_28/comoving_echo/shared_order/einstein_domain/README.md). Fix a Schwarzschild mass length m between 0 and 1 in construction units. Write N for the stationary lapse and n for its optical index in isotropic radius. The two sends are at radius 32 on radial rays separated by 1/256 radian. Place each reception farther out on its own ray at the radius r solving

`∫₃₂ʳ n(x) dx = T.`

The integrand is strictly positive and at least one. On this region it is at most 226981/212400, less than T. Thus the two spatial segments have the same Euclidean length strictly above one and at most T. Their endpoint radii depend on m. For each segment the integral is the shortest possible optical time, even if the surrounding spatial region were opened. Every spatial curve from radius 32 to radius r has optical length at least the change of an antiderivative of n along its radial coordinate. The straight radial curve attains equality. The marked endpoints are consequently null. A reception at any earlier point of that receiver's timelike worldline would, by continuation along the receiver, give a timelike path to the marked event. This contradicts the optical lower bound. The light arrives first along the designated ray.

Keep both marked segments inside the spatial domain. Place the remaining graph vertices in general position in a small ball about their common neighbourhood at radius 32.5. No other edge joins two of the four fixed vertices: this follows directly from their ranks and predecessor lists. Hence every other edge starts as a chord shorter than one. Its interior can be kept disjoint from the marked segments and other edges by generic placement, and lengthened to exactly one in its own small neighbourhood. The disjoint reserved segments are the only edges with both vertices fixed. Take a sufficiently thin open neighbourhood of the resulting finite graph. As in the original construction, intrinsic Euclidean distances in this neighbourhood are bounded below by the graph's intrinsic distances minus 1/4. Every graph edge has length at least one, so the intrinsic Euclidean distances in the neighbourhood also exceed the unweighted graph distances minus 1/4.

Each ordinary edge has optical time strictly less than T. Every directed chain of at least two edges contains an ordinary edge, since the marked pairs are disjoint. Thus all 10,129 other ordered pairs are strictly timelike. The 61,500 incomparable pairs retain their spacelike signs by the same backwards-step bound. Both marked edges join different writers. All 32 successive home-clock edges therefore retain the full proper-time budget of the earlier proof. After the same scale choice, each measured interval fits along a smooth timelike trajectory, with the four writers free to accelerate between appointments. All four histories restrict the same event map on their overlaps. The clock tolerances propagate the joint phase errors at the fitted gains as in the [clock calibration](../../row_28/comoving_echo/shared_order/calibration/README.md).

## An observer comparison that differs

Consider two supported clocks comparing closely spaced crests along one fixed marked segment. Their received-to-emitted spacing ratio is N(r)/N(32). The optical integral that fixes r gives disjoint predictions in three example geometries. By monotonicity of n, the length r−32 lies between T/n(32) and T/n(34). The replay uses rational arithmetic for these enclosures.

| Mass length | Fractional increase of outer spacing over inner spacing, ppm |
|---|---:|
| 0 | 0 |
| 1/2 | 515.06 to 515.98 |
| 1 | 1000.04 to 1003.59 |

The supported clocks are additional instruments. The measured spacing across the two separate appointments of the moving reporters fits all three examples. Stationarity through a repeat measurement, the physical propagation rule and the source fixing the mass length require independent identification. The construction permits arbitrary acceleration and selects a restricted accessible spatial region for each mass. It demonstrates joint compatibility with two prompt signals, including for zero and nonzero tidal curvature; it does not assign a universal speed to the native electric readout.

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.two_light_arrivals.measure
```
