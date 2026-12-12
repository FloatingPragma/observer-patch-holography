# Can four observers interpret the first field response as a static light distance?

Observers **1, 13, 53 and 22** take turns sending a pulse to the other three on the complete Level 1 sphere. In this cyclic order each home clock gives corrected returns of **4, 8, 4** to its next, opposite and preceding station. Calling the longer return a diagonal does not fix any position or angle. Even if each clock has a different unknown constant gain, these returns cannot all be prompt light distances in any one unobstructed static flat or de Sitter patch. The contradiction survives errors of **0.97 local comparisons per corrected return**. [Signed records and phase pairs](readings.json) · [Protocol and selection](PLAN.md)

This tests a premise of the [vacuum inference](../README.md). On the vacuum Einstein branch a calibrated de Sitter rate would give $\Lambda=3H^2/c^2$. Here the sharp field front fails a necessary test for that optical interpretation at every rate including zero. The hands resolve an effect of the propagation rule. They supply no measurement of cosmic acceleration. The test leaves the [fixed Level 202 capacity prediction](../fixed_capacity/README.md), the common vacuum reference and the physical horizon identification separate. A long-wave or late observer's signal can have different propagation.

## What the four clocks read

Use the [boundary transponder](../../row_21/optical_distance/README.md) on four ports with disjoint sets of reporting owners. The one-comparison circulation calibration predicts a short path through either of two intermediates for the same pair of opposite ports. Among 11,019 cyclic quartets with disjoint rims, two tie for the largest predicted minimum squared excess. Lexicographic order selects faces 1, 9, 25, 12. This selection is retrospective on a chart whose first arrival matrix was already known. The new test uses independent signed boundary echoes, local phase readings and a variable turnaround. No part of the curvature test uses a fitted celestial bearing, a centre, a clock in seconds or the area of a horizon.

| Home | Clock seam | First neighbour | Opposite | Other neighbour | Home delay |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 13 | 53 | 22 | 6 |
| 13 | 22 | 53 | 22 | 1 | 4 |
| 53 | 84 | 22 | 1 | 13 | 4 |
| 22 | 34 | 1 | 13 | 53 | 3 |

Each host reads an outward electric seam twice in succession. A freely rotating line of the same complete sphere supplies a hand. On opposite hand preparations the half difference isolates the hand and the mean gives the pulse. In all trial arms the mean agrees with the original signed samples to $10^{-11}$. On the undriven calibration the 39 consecutive pairs recorded at each host have minimum separation at least 797,675 counter divisions in the largest component, at $10^{-8}$ per division. The clock reader accepts a unique pair to within two divisions on both components. It reads launch and return from those pairs alone.

The preparation uses the Collider's highest isolated transverse eigenmode and the declared native face step, including its area weights. For electric reading $E$ the undriven second difference is $-h^2 C A^{-1} C^\top E$. A nonzero eigenline with $0<h^2\lambda<4$ therefore rotates by a fixed angle per comparison. The numerical preparation rounds face coefficients to a dyadic grid before applying incidence, preserving zero electric divergence at every owner. The hand table only resolves the tested window, with one comparison as its local unit. Commissioning the mode, matching two preparations and attaching one field operation to a local comparison are supplied. The reader requires neither the eigenvalue nor a common physical clock. Varying a host's gain by path or during a trial is outside the test.

Each addressed station reports oriented outward samples along the archived supplier paths. The normal transponder integrates them with its native area calibration. A second decoder simply sums the signed incoming impulse, using active minus silent on the home leg. Its first sample above $10^{-6}$ reproduces each trigger after relay delays. A division is $10^{-9}$ per outward reading and the replay checks the trigger margin after rounding on every seam. An opposite launch preserves every duration. A silent reflector produces no home contrast through the end of the observation at index 39. The pulse, matched blank and report service are commissioned operations on release wiring.

**Removing delay on the home clock.** Let $L_i$ be one local sampler comparison plus the longest report path at home, and $F$ the far delay expressed in unknown home units. Compare the ordinary return $T$ with $T'$ after the reflector waits one extra copy of its own sampler and report delay. On a stationary path the same remote interval contributes the same elapsed home time on both flights. Thus $T=D+L_i+F$ and $T'=D+L_i+2F$, giving

$$D=2T-T'-L_i.$$

For example, observer 1 launches at phase index 3 and answers from 53 reach it at 21 and 25 on the two preparations. Its two durations are 18 and 22. Subtract its home delay of 6 to obtain $2(18)-22-6=8$. The analogous results for 13 and 22 are both 4. This correction does not subtract a remote proper time from a local one.

## A necessary comparison for any static rate

Use light speed one. In static de Sitter coordinates set $u=\operatorname{atanh}(Hr)/H$. Setting the spacetime interval to zero gives optical length element

$$d\ell^2=du^2+\left(\frac{\sinh(Hu)}{H}\right)^2d\Omega^2.$$

For $H=0$ this is Euclidean. Otherwise it is hyperbolic with curvature $-H^2$. Assume the same four stationary point ports, reciprocal unobstructed minimizing paths, fixed turnaround calibration, and a constant gain at each home. The gain absorbs its lapse and the two legs. No observer must be identified as the geodesic centre.

In either geometry the squared distance from a point $P$ to the midpoint $M$ of a segment $AC$ satisfies

$$4d(P,M)^2+d(A,C)^2\le 2d(P,A)^2+2d(P,C)^2.$$

To see this in the hyperbolic case, put the polar origin at $P$ by a hyperbolic isometry. Along a unit speed geodesic with radial distance $r(t)>0$, the radial geodesic equation of the optical metric gives $r''=H\coth(Hr)(1-r'^2)$. Hence $(r^2)''=2r'^2+2Hr\coth(Hr)(1-r'^2)\ge 2$, since $|r'|\le1$ and $z\ge\tanh z$ for $z\ge0$. A geodesic through $P$ has $r^2=(t-t_0)^2$. The Euclidean second derivative is also two. Convexity of $r(t)^2-t^2$ gives the midpoint inequality.

Write $a,b,c,d$ for consecutive sides and $x,y$ for diagonals. Apply the midpoint inequality to the two other stations with $AC$ the first diagonal. If their distances to its midpoint are $e,f$, then $y^2\le(e+f)^2\le 2(e^2+f^2)$. Adding gives

$$x^2+y^2\le a^2+b^2+c^2+d^2.$$

Three stations would only give a triangle and every consistent nondegenerate triangle has a flat realization. With four, each station can compare the squared opposite duration to the sum of the squared side durations **on its own clock**. Every measured difference equals $8^2-2(4^2)=32$. Dividing by that station's positive squared gain preserves its sign. Adding all four inequalities counts each edge twice, contradicting the bound. [Lean proof of delay cancellation, error margin, midpoint reduction and contradiction](Optical.lean) · [Earlier static triangle comparison](../radar_chords/README.md)

At independent absolute error $0.97$ on each **corrected** duration the smallest possible local difference is still $7.03^2-2(4.97^2)=191/10000$. Error one can erase the sign. The tolerance applies to the calibrated return. How closely this front represents a continuum travel time remains unknown. Synthetic optical squares of radius one with consecutive right angles have diagonal 2 and sides $\sqrt{2}$ at zero rate or $2\operatorname{asinh}(\sinh(1)/\sqrt{2})$ at unit rate. The same test accepts both under four different clock gains. It cannot distinguish those rates merely by passing.

## Reproduction

The dated Level 1 manifest of release `20261203-electric-seams-v1` has SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [acquisition](measure.py) checks the run file, full enrollment and the three Collider sources against the [previous authentication](../optical_area/readings.json). Use the sibling Large Defect Collider checkout at `c8c80afcab1a87d49903cde87551c23c98fd5aa2`. From the RER root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_28/clock_invariant
python3 -B "$p/read.py"
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.clock_invariant.measure
(cd Lean && lake env lean -j 1 "../$p/Optical.lean")
~~~

The [standalone reader](read.py) discards the predicted distances, derived stamps and trigger labels. It recovers all four bounds and rejects a missing impulse, an unknown phase pair and a premature return. The full replay accepts `--level-manifest PATH` on another mount or `--archive-only` to use the checked-in small-sphere archive and the previously authenticated manifest digest.
