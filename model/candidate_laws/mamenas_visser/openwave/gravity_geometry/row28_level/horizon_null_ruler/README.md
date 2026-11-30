# What the level-202 direction and angular readers measure

The matched records resolve a signed direction for each center gateway and distinguish each of four tagged replies from its withheld control. Both endpoints of every gateway lie at the same assigned radius of the angular carrier. The angular detector returns the same value in each reply and withheld pair. These observations supply direction and authenticated reception. An areal drift measurement requires tracking a radial light front between calibrated areal positions or measuring its equivalent transverse beam expansion. [Reproducible check](check.py) · [Finite receipt](result.json)

## Same-shell chord control

Recover all three reciprocal gateways of the archive center and recheck the endpoints' winning port assignments. The interval calculation uses 1,152-bit outward rounding. Let \(u,v\) be the two unit carrier positions, \(d=\lVert v-u\rVert>0\), and \(k=(v-u)/d\) the registered chord tangent from the center owner to its peer. The same direction in the departure, arrival and midpoint frames gives

\[
k\cdot u=-d/2,\qquad
k\cdot v=d/2,\qquad
k\cdot\frac{u+v}{\lVert u+v\rVert}=0.
\]

These are exact since \(u\cdot u=v\cdot v=1\). Thus an inward projection at the departure is also the prediction of a chord connecting two points at equal radius. The archive supplies normalized angular positions. A signed projection from their chart carries no independent observation of displacement between areal spheres.

| Center, peer ports | Peer offset | Departure-normal projection in \(10^{-62}\) | Arrival-normal projection in \(10^{-62}\) |
| --- | ---: | ---: | ---: |
| 10, 8 | −12 | [−5.574639, −5.574638] | [5.574638, 5.574639] |
| 3, 0 | +1 | [−4.905357, −4.905356] | [4.905356, 4.905357] |
| 1, 2 | −5 | [−5.422447, −5.422446] | [5.422446, 5.422447] |

The signed projection is a component of a unit direction in the supplied mesh frame. The separate OW-29 retained emitter measures polarization along a certified receiving chord. Its chord projection is an angular measurement with no calibration to radial motion on this center preparation. The OW-20 two-sided spherical field calculation supplies interior and exterior radii in a comparison geometry. Its native acquisition measures screen travel times. [Emitted-polarization instrument](../../../row_29/emitted_plane/README.md) · [Supplied spherical field comparison](../../../row_20/clock_return_field/README.md#what-a-spherical-bulk-would-give-at-the-same-owners)

## Angular readout with and without the reply

At each of the 1,000 center sweeps, read the two polarization click words \(a,b\) in the registered port frame. The paired quadrupole statistic is \(a^\mathsf{T}Kb/720\), with \(K_{pq}=5P_2(\hat n_p\cdot\hat n_q)\). Its integer numerator ranges from −14 to +28. The independent 48-sweep pilot agrees on all input clicks and all 48 numerators.

| Center sweep | Register of the reply | Paired angular numerator with echo | Numerator with reply withheld |
| ---: | --- | ---: | ---: |
| 135 | 143 at port 1 and 149 at port 3, zero at either withheld port | 0 | 0 |
| 140 | 153 at port 1 and 17 at port 3, zero at either withheld port | 8 | 8 |

The echo and withheld comparisons use the same center clock counts and both have identical center click words at return. The reply is encoded in the gateway sign bank. Both directions of each antipodal booking preserve either endpoint's delivered stock at every allowed count. The clock and polarization records agree on the matched center material while the sign banks detect the reply. The paired quadrupole statistic is a correlation of local polarization clicks. A change in a tagged beam's transverse size is a separate readout. [Tagged bookings and controls](../horizon_diamond_transport/README.md) · [Independent angular pilot](../../../../../../experiments/mamenas_visser_formation/LSS202.md#read-the-center-on-its-material-clock)

## Why a radial observation is needed

Even complete null timing on a fixed spherical station set can leave radial areal drift undetermined unless the admissible spacetime branch supplies more structure. For an analytic control, let \(x=r/R_*\) and use \(\widetilde g_s=e^{2s f(x)}g_{\rm flat}\), with \(f(x)=x^2(x^2-1)/2\). The factor is positive and equals one at the center and the screen. The screen's proper area and station-clock rates agree with the flat control, and the unparametrized null paths and their coordinate flight times agree by conformal invariance. The physical areal radius along a ray is \(\widetilde R=r e^{s f(r/R_*)}\). Since \(f'(1)=1\) and an ingoing radial ray has \(dr/dt=-c\), the derivative at the screen is \(-c(1+s)\). The choices \(s=0,-1,-2\) give, respectively, negative, zero and positive drift. This example compares instruments insensitive to the off-screen conformal factor. It imposes no vacuum field equation. [Existing conformal control for the curvature readout](../../README.md#from-a-local-clock-to-a-distance-measurement)

The center halo and tagged gateway schedules provide no radial-normal receiver or calibrated off-screen separation. The first direct discriminator is a tracked ingoing front with measured transverse separations on two cuts, a common proper clock, and an independent null calibration. The physical drift value in the receipt is unset. Equal assigned endpoint radii in the carrier mesh provide a control against substituting a chart identity for that measurement.

## Reproduce

Run from the RER root. The checker binds the registered protocol, angular inputs, center archive, center clock and tagged transport receipt.

~~~sh
archive=model/candidate_laws/mamenas_visser/openwave/submission_readiness/new_material/archive_data
protocol='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m \
  model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_null_ruler.check \
  "$archive" "$protocol"
~~~
