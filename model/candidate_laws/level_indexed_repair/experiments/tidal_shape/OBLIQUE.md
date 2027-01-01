# Six ranges suffice even during uniform expansion

**2a and 2b · Extension of the [pilot comparison](README.md).**
The three probes can start in oblique directions. They can be
moving apart or together at an unknown common fractional rate.
The same shape comparison works, subject to a test for rotation.

## Which readings enter

At a single observer take three independent, infinitesimal
separation vectors as the columns of $J$ in a nonrotating local
frame. Take the first along the pilot. Measure the three squared
ranges $D_{0i}$ and the three $D_{ij}$ between tips. Write
$G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$. This requires local spatial
ranges in the observer's rest frame. Then $G=J^T J$. Replace
the shape in the pilot test by

$$
 F=\tfrac12\log\frac{D_{01}^3}{\det G}
   =3\log L_1-\log|\det J|.
$$

At orthogonal release this agrees in value with the earlier
reading. Use the determinant at every phase mark, since angles
can change. Common gain cancels at each reading. A nearly flat
arrangement can amplify range errors. Require a positive lower
bound on the determinant over the measurement intervals.

Suppose $J'=HJ$ at release for any scalar $H$ and
$J''=KJ$ by the deviation hypothesis. Primes here are proper
derivatives in the local description. The first derivative
of $F$ vanishes. The second derivatives of $\log L_1$ and
$\log|\det J|$ are $K_{11}-H^2$ and
$\operatorname{tr}K-3H^2$ respectively. Hence

$$
 \frac{d^2 F}{d\phi^2}
 =\frac{3K_{11}-\operatorname{tr}K}{\omega^2}.
$$

This removes orthogonality of the three probes and a known
initial expansion rate from the three- and ten-observer tests.

## A control the ranges alone can miss

If instead $J'=(HI+W)J$ for a skew matrix $W$, every initial
fractional range slope is still $H$. Yet the numerator gains
$3\|W e_1\|^2+\operatorname{tr}(W^2)$. A spin of magnitude
$s$ about the third axis adds $s^2$ even in flat space.
Independently constrain rotation relative to a nonrotating
frame or propagate a bound on this term. With an angular rate
bound $s$ in radians per unit pilot phase, the possible absolute
error in $Y$ is at most $2s^2$.

With two extra moving tips, [fourteen ranges](FIVE.md) can
separate spin from tides even for unknown initial velocities.
The existing six-home survey fails the motion test.

The [two paths from 18](loops/README.md) test opposite senses
on one receipt clock. The [six-observer comparison](loops/SOURCE.md)
identifies which variation in relay timing can mask a circulation.

## Can 18 form the comparison?

On the [two-reader survey](../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/joint/README.md)
use observer 18 and tips 7, 35 and 9. In the projection for
outside grants, $3p_{18}=v_7+v_{35}+p_9$ so the three directions
sum to zero. This detector is singular. Replace the last tip by
20. The new determinant is strictly positive on both constructions.
The following first-contact readings use the matching ingress
as the first vector. The routed control repeats the first row.

| Credit at 18 | Ingress | $\exp(2F)$ from outside purchases | $\exp(2F)$ from all six purchases |
|---:|---:|---:|---:|
| 54 | 7 | 2.596006 | 0.880690 |
| 56 | 35 | 1.975639 | 0.780193 |

The two assignments differ by more than a change of length units.
A separate shape instrument could distinguish them. These are
work readings on separate copies of the incoming event. Differencing
the rows would mix two preparations and axes. Neither row gives a
tidal acceleration. The outstanding measurements are a pilot and
free probe shapes at successive phase marks in one preparation,
with a rotation check.

Run **python3 -IBS oblique.py** for the three measured surveys
and 243 exact controls. The controls differentiate the three
columns directly, including mixed terms in the volume derivative.
