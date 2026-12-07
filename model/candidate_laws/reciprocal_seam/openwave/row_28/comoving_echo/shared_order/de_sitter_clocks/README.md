# Can the four clocks select the de Sitter rate?

The four writers' 379 events, their 32 elapsed clock intervals, and even two specified first-light arrivals have a common smooth description in an open region of four-dimensional de Sitter spacetime. A continuum of positive curvatures gives exactly the same comparisons. The earlier [19-event static construction](../../../simpler_route/ORDER_SCALE.md) assigned proper clock steps at fixed stations. Here the elapsed intervals come from the four fitted phase hands. The reporters can accelerate between records. [Receipt and release digests](readings.json)

## Existence on the finite observer domain

Use the flat member of the [two-ray construction](../../../../row_27/two_light_arrivals/README.md). Its spatial domain U is a connected open neighbourhood of the finite spatial graph. Its two designated radial segments each have length 9/8, and each ordinary graph edge has length one. The conformal time assigned to version v is η=9v/8, so the sample spans 0 to 9. Observer 0 and the writers 1597151106, 1597151119 and 1597151113 share the same event assignment. Conformal time is a coordinate of this example.

With c=1 choose scale S=32 in the reference hand's calibrated units. For every 0 ≤ H < 1/(9S), give U times an open time interval around the sample the metric

    g = a(η)²(−dη² + dx²),    a(η) = S/(1−SHη).

For positive H take the interval below its pole. In the proper time of a fixed-coordinate observer, dt=a dη, and da/dt=Ha. These are flat spatial slices of an exact de Sitter solution with Ricci tensor 3H²g. H=0 gives flat spacetime. The positive factor preserves all causal curves with their orientation, and therefore both earliest null arrivals, 10,129 other timelike pairs and 61,500 spacelike pairs. The spacelike count uses paths in the declared region. The value 1/288 is a sufficient range for this placement and scale, unrelated to a bound measured from radar. [Standard solution](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html#S4.SS2.SSS1)

The four clock hands need a separate argument since a conformal factor changes proper time. On each ordinary home edge the available conformal time is 9/8. Move almost at light speed along its unit length and wait for the remaining time. As a≥32 on the sampled interval, smooth profiles can achieve durations arbitrarily close to or greater than 32(9/8−1)=4. In the same edge add a short reversal and traverse almost 9/8 at speeds approaching one. Smooth the turn and the endpoint stops in ever shorter intervals. Since a is bounded above for each H on the finite interval, the elapsed proper time then approaches zero. Interpolate the smooth profiles in the edge arclength coordinate. They share stationary endpoint neighbourhoods and have speed below one throughout, so every intermediate elapsed duration is attained. Concatenation gives one smooth trajectory for each writer. The replay recomputes the causal labels and both named marks, unwraps the original clock counts, and checks all simultaneous phase bounds at the fitted gains. The full envelope is 1.40895 to 1.48516, inside (0,4).

## One finite comparison on which the examples disagree

Place two additional freely comoving clocks along a short straight part of the first ray. The central clock and the beacon maintain fixed comoving coordinates. The centre emits two marked pulses eight proper clock units apart. The beacon immediately reflects the first, whose round trip takes 16 central clock units, and measures the proper interval B between the two receptions. These two preparations can be held fixed in each example by ranging the beacon at the first launch. All legs fit inside the straight segment. In the above coordinates the arm is shorter than 16/(2S)=1/4 and the second launch occurs before η=8/S. Flat spacetime gives B=8.

For positive H, normalize the first launch to planar proper time zero and absorb the initial scale factor into the comoving distance. The first round trip fixes the one-way conformal distance through Hχ=(1−exp(−16H))/2. The two beacon readings therefore obey

    exp(−HB) = [exp(−8H)−Hχ]/[1−Hχ].

The [Lean algebra](FreeClock.lean) eliminates the arm from these two measurements. The replay bounds the resulting logarithms using rational series with remainder terms. For H=log(1025/1024), B lies between 8.062 and 8.063. For twice that rate it lies between 8.125 and 8.126. These physical preparations apply to the comparison geometries. The four archived clock trajectories are free to accelerate, and the native pulse test identifies two marked exchanges. Establishing comoving trajectories and prompt propagation through the repair law would let native observers use this discriminator. The fixed-screen prediction also requires the measured area to belong to the same observers' effective horizon. The fitted hand has no established conversion to Planck or SI time here.

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.shared_order.de_sitter_clocks.measure
(cd Lean && lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order/de_sitter_clocks/FreeClock.lean)
~~~
