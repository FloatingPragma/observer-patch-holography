# Three direct messages between free clocks

Observer 0 sent three identified messages at records 9, 35 and 61. The neighbouring observer accepted them at 10, 36 and 62. Both gaps are 26 on either clock. This holds on every one of six routes across two levels, including a route from which no reply arrived in the tested window.

**If the messages were direct light between distinct freely falling observers in a common de Sitter vacuum, the second reception gap would have to be longer.** The two clocks may differ by any constant gain and any offset. Neither a reply, a common time origin, a comoving target nor knowledge of a spatial direction is required. The comparison excludes the simultaneous exact identification of these booked dates with prompt light events and these record clocks with the two free proper clocks. It gives no exclusion of positive curvature from the finite detector readings.

[Design](DESIGN.md) · [Source comparison](../comoving_echo/README.md) · [Dates and errors](dates.json) · [Finite inequalities](Affine.lean) · [Rate recovery](inverse.py)

## Why the spacing must increase

Let H be the positive vacuum rate. Write a and b for the dimensionless proper spacings H times the actual elapsed seconds on the emitter and receiver. Reconstruct a unit de Sitter hyperboloid with inner product of signature (−,+,+,+,+). This is a mathematical representation of the proposed free-clock and light comparisons. [Geodesics in this representation](https://arxiv.org/pdf/astro-ph/0307311#page=5).

A free clock at a point X with unit future velocity U has position X cosh(a) + U sinh(a) after a. Indeed its ambient acceleration is normal to the hyperboloid and differentiating X·X = 1 twice gives X″ = X. A null geodesic has zero ambient acceleration by the same calculation. Thus the difference L = Y − X of the two endpoints of any direct reception is a nonzero future null vector with X·L = 0. These are the geometric hypotheses.

Choose the emitter rest frame at the middle emission. Put X₀ = (0,0,0,0,1), its velocity along the time axis, and the middle ray along spatial direction one. The linear functional f(Z) = Z⁰ − Z¹ then vanishes on both middle events. Its value g on the receiver's middle unit velocity is strictly positive.

At the other emissions X has components (s,0,0,0,c) with s the signed hyperbolic sine of the elapsed time and c the hyperbolic cosine. Write d for the positive time component of the outgoing ray and z for its fifth component. Tangency gives cz = sd. Thus z is nonzero. Nullity gives d² ≥ (L¹)² + z² and hence **f(L) > 0** at both outer dates.

Let a₋, a₊ and b₋, b₊ be the positive successive intervals on the two clocks. Projecting the two endpoint differences onto f gives

$$
0 < \sinh a_- - g\sinh b_-, \qquad
0 < g\sinh b_+ - \sinh a_+ .
$$

Consequently equal emission spacings force b₊ > b₋. More generally the ratio of the two hyperbolic sines must strictly increase. The [Lean proof](Affine.lean) checks the tangent and null inequalities, the projection argument, the equal-date contradiction and the timestamp error budget. The hyperboloid and identification of light and proper clocks are inputs. In flat geometry two stationary clocks a constant distance apart give exactly the observed equal gaps. Two dates alone give one interval on each clock and cannot test its growth with unknown gains.

## What the instruments resolve

The [reader](measure.py) uses all 42 outward dates, seven at each gateway, from the archived passive beacon study. Four equally spaced triples occur on each route, including the first three launches and the widest triple above. They share dates. The original five-message design is stronger than necessary. Each triplet gives zero second difference in record counts. An acceptance requires a productive comparison. A timestamp of that comparison can differ from the light arrival time.

On slot zero at each level, recover the central and remote phases separately from the cosine and sine counts. The simultaneous 99% bound is 0.008272 radians on a single stamp. A second difference has error at most four times this, about 0.03309 radians, even with correlated errors. For the widest triple the remote differences are +0.001245 radians at Level 13 and +0.005027 at Level 202. Neither determines a sign. The phase test also allows the central launch times to be equally spaced. Both gains and the absence of missed cycles in the hand are calibrated assumptions.

| One-way comparison | Largest error at Level 13 | Largest error at Level 202 |
| --- | ---: | ---: |
| Flat, separation one light tick | 0.001683 | 0.001690 |
| Level-specific horizon rate on the Planck tick | 0.002144 | 0.001690 |
| Rate 0.0001 per tick | 0.002601 | 0.002653 |
| Rate 0.002 per tick | 0.039380 | 0.037791 |

The table uses maximum absolute remote residual in radians across seven acceptances at each calibrated slot. The tests assume a comoving source with flight time one tick at launch 35, one hand increment (5−√5)π/12 per tick, and aligned launch origins for the controls only. For the constant expansion controls the arrival at launch t is

$$
u(t)=t-H^{-1}\log[1-(1-e^{-H})e^{H(t-35)}] .
$$

The positive controls increase strictly. The largest rate misses the phase boxes **for this particular range and calibration**. Under the conditional screen rate the widest second difference is 3.8811 × 10⁻⁶ ticks at Level 13 and 6.3032 × 10⁻¹²⁰ at Level 202. Even the larger effect is below the detector error. The [one-pulse area study](../absolute_calibration/README.md) identifies a further assumption in using a Planck time here.

## How the clocks alone could determine a rate

Add two premises for this inverse problem. First the observers are comoving in the flat expanding vacuum chart. Second both clocks have independent proper units on the same standard. Emissions are separated by T and the two consecutive reception gaps are u and v. For a fixed comoving separation the null integral makes the difference of emission and reception exponentials constant. Put x = exp(−HT), y = exp(−Hu), z = exp(−Hv). After dividing by the first emission exponential we have 1−r = x−ry = x²−ryz, with unknown initial ratio r. Elimination gives x(1−y) = y(1−z) and thus

$$
e^{H(u-T)} = \frac{1-e^{-Hv}}{1-e^{-Hu}} .
$$

For v > u > T the left side increases from one and the right side decreases from v/u to one. Its logarithmic derivative is v/(exp(Hv)−1) − u/(exp(Hu)−1), negative since x/(exp(x)−1) decreases for x > 0. There is exactly one positive root. Given that rate, any later emission at offset t has reception offset w satisfying

$$
1-e^{-Hw}=(1-e^{-Hu})(1-e^{-Ht})/(1-e^{-HT}).
$$

The [numerical control](inverse.py) uses only the first three emission and reception intervals to recover each planted rate and predict the other four dates. It rejects a one-tick late last reception and finds no positive root on exact equal intervals. It uses 300-digit arithmetic for the artificial controls. This precision is unavailable in the recorded phase experiment. A rate estimated from dates is a test of a separate prediction of Λ. Inserting that rate as a calibration of the screen would fit the observable.

## Reproduction

Release `20261203-electric-seams-v1`. Level 13 manifest SHA-256 `33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45`. The Level 202 timing archive is the radius-3,000 cut, SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Its hand counts belong to that cut. The radius-7,904 comparison in the [separate field test](../horizon_identity/README.md) uses the same release. The source and manifest digests are checked on replay. The mounted regeneration matched the source byte for byte.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/one_way
python3 -B "$d/measure.py"
python3 -B "$d/inverse.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Affine.lean")
~~~
