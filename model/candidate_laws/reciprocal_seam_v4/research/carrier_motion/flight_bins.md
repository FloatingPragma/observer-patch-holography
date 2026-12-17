# Can arrival between clock returns explain the exchange records?

**2a · Local measurement.** A and E compare the terminal placement of the weak pair W on fresh launches. Around the cycle BC → BE → DE → CD → BC each arrow is detectable at the first complete return. The reverse of each arrow becomes detectable at the second return. The distinction holds for every order of the two weak marks and three colours, including coherent preparations.

**2b · Shared geometry.** The order excludes a reciprocal travel time for the first detection under the cumulative response test below, even if actual arrival dates vary inside the bins. The test admits arbitrary stationary endpoint delays and a separate emission phase distribution for each launch. It applies to a receiver that marks arrival by its test. Terminal occupancy alone can also result from transient or directed exchange. A separate signal could supply a distance.

[First support at complete returns](native_echo.md) · [Inputs and measurements](flight_bins.json) · [Experiment](flight_bins.py) · [Checks](test_flight_bins.py) · [Finite inequalities](FlightBins.lean)

## One guide and two added settings

Use release 20261203-electric-seams-v1, level202-r3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The [archive opening](opening.json) supplies the five holders A through E at 1597171498, 1597171509, 1597171517, 1597171519 and 1597171516, the strict BC service and the contact priorities. The arrival versions at observer 0 provide no flight time.

**Simulated follow-up.** Use zero exterior flux and the registered BC, AB with CD, DE sequence. A and E match one complete return by the [two local beats](strand_clock.md) on replicas. The order test needs only that same stopping rule. The placement detector uses the weak prefix counts from the two-ended cut records in [the survey](native_echo.md). The timing calculation assumes that the reported prefix counts can be read at the stopping mark. Transmitting or comparing those reports later does not date a flight. Each row records one terminal placement per copy, with no monitoring during the flight.

BC keeps its strict launch with colours 2, 3, 1 at A, D, E. CD, BE and DE are prepared comparison settings with W at the indicated placement. Retain BC and CD counts from [the four-launch experiment](pair_transit.json). Add BE and DE using the uniform mixture over the twelve internal orders as at CD. Use 65,536 independent trials at each stop for each launch. The order tests use probabilities calculated on the same sector. The counts are simulated observations of those probabilities.

| Launch | Forward | Return 1 hits | Reverse | Return 1 hits | Return 2 hits on reverse |
| --- | --- | ---: | --- | ---: | ---: |
| BC | BE | 8,209 | CD | 0 | 872 |
| BE | DE | 16,394 | BC | 0 | 3,066 |
| DE | CD | 16,480 | BE | 0 | 1,062 |
| CD | BC | 8,143 | DE | 0 | 3,118 |

For every ordered pair of distinct placements test reachability under the successive swaps. This gives exact zeros. For a possible transition write \(B=P_j^*U^nP_i\), with \(P_i\) the twelve orders and \(U\) the full return. The diagonal minus absolute off-diagonal sum of every row of \(B^*B\) gives a probability lower bound by diagonal dominance. At 160-bit interval precision every possible off-diagonal placement hit at the first stop has probability above 0.06243 for every normalized preparation at the source. The four forward probabilities exceed 0.12494 at stop one. The four reverse probabilities exceed 0.001548 at stop two. Independent dense gate products check the least singular values. Reversing the layer order as a mathematical control transposes the transfer and reverses the cycle. The archive fixes the actual ordering.

## What continuous dates can fit

In the [four settings](pair_transit.py) AB, BC, CD, AD, put \(h=(0,1/4,0,1/4)\). Let \(d\) be the measured paired distance. Assign trial dates

\[
 T_{ij}=2.56\left(0.8\, d_{ij}/d(AB,BC)+h_i-h_j\right).
\]

For each nonself reading these dates lie more than 0.1006 modular units inside the indicated window, even taking the latest possible preceding stop and the earliest possible closing stop. These are constructed dates within the measured uncertainty about arrival inside a return. There is no sub-return beat measurement here.

## Why the cycle is decisive

Let \(q_{ij}=q_{ji}\) be any reciprocal flight times and \(v_j\) stationary receiver delays. Each source i may use a separate deadline \(t_i\), incorporating its own emission latency. Suppose the response at the first test is

\[
 p_{ij}=g_{ij}F_i(t_i-q_{ij}-v_j),\qquad g_{ij}>0,
\]

where \(F_i\) is any common nonnegative nondecreasing response for the two destinations of that launch. A distribution of emission phases enters through this response. Positive versus zero support is unchanged by arbitrary positive gains. With indices running around the cycle the two records of each source require

\[
 q_{i,i+1}+v_{i+1}<q_{i,i-1}+v_{i-1}.
\]

Summing these four strict inequalities puts the same sum on both sides. No choice of dates can resolve that contradiction. Neither spatial dimension nor constant speed enters.

A count-only check permits a forward gain up to 370 times the reverse gain per source. For every first-stop category use its observed fraction minus .012 as a lower bound. For a zero count use .0003 as an upper bound. With \(n=65536\), simultaneous failure is at most \(40(\exp(-2n\cdot .012^2)+(1-.0003)^n)<3.70\,10^{-7}\) by the one-sided concentration and zero-count bounds. Each forward lower bound exceeds 370 times the reverse upper bound. This concerns the stated sampling model. The exact block calculation needs no upper bound on gain.

**Minimum for this comparison.** For each of the 120 triples of placements, assign symmetric durations 7, 8 or 9 to pairs hitting at the first stop in both, one or neither direction. All obey the triangle inequalities. The script finds a permutation of offsets \(0,1/8,1/4\) making \(q_{ij}+h_i-h_j\le 8\) hold exactly at all first hits in that triple. Four placements are therefore necessary for the binary first-stop test with an unspecified reciprocal metric. Replacing BC with AC also gives a four-cycle. A directed alternative fits the full cycle data with durations 7 for first hits, 9 for second hits and test dates 8, 16. It satisfies the directed triangle inequalities.

## A quantitative check against the ruler

Use BE and CD as launches, DE and BC as receivers. The primary single-holder distances give \(b=|BD|/2=0.85065080835\) and \(c=|CE|/2=0.80901699437\). Write \(x,y\) for successive half-width gaps BE to BC and BC to DE, each scaled by the same nonnegative depth factor. CD and BC have equal width. The difference of forward and reverse range sums for these two launches is

\[
 \Delta=\sqrt{b^2+(x+y)^2}+b-\sqrt{c^2+x^2}-\sqrt{c^2+y^2}
 > b-c>0.04163.
\]

Indeed \(f(s)=\sqrt{c^2+s^2}\) is convex, so \(f(x)+f(y)\le f(0)+f(x+y)\) for \(x,y\ge0\). The timing order requires a negative difference. For constant speed with stationary offsets, additional route errors in range units must exceed \(\Delta/4\) on some arm. The measured paired scale gives \(\Delta=0.11193322\), requiring more than 0.02798. At this scale each first hit is individually farther than its delayed partner. BE detects DE at 1.00000 before BC at 0.92626, and CD detects BC at 0.85065 before DE at 0.81246. Even a separate nondecreasing travel-time function of range at each launch would require the DE receiver to be faster than BC in the first comparison and slower in the second. Both inequalities also hold with zero depth. On the [second orientation](transit_limits.md), three equal-width standards BC, CD, DE have \(b=c,\ y=0\) and hence exact equality, again incompatible with a strict order. Both use the [two calibrated pilot banks](native_echo.json) on their survey confidence event. The second guide requires the held exterior.

The missing comparison is a detector whose reading survives passage, with independently calibrated directional delays or verified reciprocal timing. Route-specific scattering, a launch phase that depends on the destination, and marks disappearing before the stop are outside the exclusion.

## Replay from reverse-engineering-reality

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$m.flight_bins" | cmp - "$k/flight_bins.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib "$k/test_flight_bins.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/FlightBins.lean")
~~~
