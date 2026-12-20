# Withhold the ordinary detector at 13

Before taking the new readings, freeze [the four-ray inversion](clock_read.json)
with SHA-256 4638181dbea1eb4f88118cea0187222b3ad27dc9c1e79b7590e234b5d0cd3b12.
The predicted plus ranges, rounded outwards, are

| Site | Short | Long |
|---|---:|---:|
| 6 | [0.7535952, 0.7536097] | [0.6318660, 0.6318821] |
| 13 | [0.0371388, 0.0371452] | [0.0371388, 0.0371452] |

The ordinary probability at 6 has already been read. The 13
prediction above is for the detector with the imaginary doublet
coefficient. Its probability was also calculable from the known law.
No measurement under that detector on these controlled exits
enters the inversion.

Keep the [two routes and both hands](CLOCK_PLAN.md), first detector
draw and all meter inputs including k = 128. Each active write
advances the origin clock by π/(6 ln 3). Use the ordinary detector
at every active site and at seal. Draw the second and later detector
uniforms independently per arm with [202612671,long,k]. Take 320
whole L0 settlements per route with k from 0 through 319. Keep
every sign. Check both service orders and all receivers.
Compare the four observed frequencies to the forecasts within
three binomial standard errors. Compare the drop at 6 with zero
using three independent sample standard errors. Report the latter
comparison even if it does not separate the routes.

Separately take 18 complete bisection steps per arm, setting only
the second active uniform slots at 6 and 13 with k = 320. Compare
the two probability brackets in each arm against the two frozen
ranges. Require overlap, allowing 1e-10 for rounding. Separate
setting detector draws from ordinary measurements.
