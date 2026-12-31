# Can 197 be inertial if the two dials measure proper time?

**A straight inertial path for 197 in flat spacetime is incompatible with the proposed common credit unit.** This statement allows arbitrary motion of 774. It needs no common date for the two clocks. It treats the ordered payments as causal and the measured whole-cycle totals as durations along the respective paths. The latter identification is a hypothesis.

Both a moving clock in flat spacetime and free clocks in curved spacetime can realize the sampled order and these durations. A sideways release would distinguish predictions left open by the timing data. These are comparison models for [level-indexed repair v0.1](WINDING.md). The final law remains open.

## 2b · Compare elapsed times without synchronizing clocks

The ordinary [order test](WINDING.md) puts both sets of marks on a single increasing scale. Proper time along a path poses a different question. A journey between two marks of 197 can pass through an interval on 774's path if matched chains connect both ends in the right order. The trip can then accumulate at least the proper time of that enclosed interval. This uses only causal connections and nonnegative time on the connecting legs.

Use \(A_i,B_j\) here for **local** readings at 197 and 774. Assume that each complete cycle of 168 gaps at 197 lasts 433 units and each cycle of 165 at 774 lasts 431 in those same units. No equality of individual steps is needed. The books give
\[
 A_i\prec B_{i+4}\prec B_{i+4+165k}\prec A_{i+7+165k}.
\]
Define the excess \(g(i,k)\) as the duration of the enclosed B interval minus the duration of the enclosing A interval. This subtracts two elapsed times. Neither start date is compared numerically with the other's.

* \(g(0,4)=425-(A_{163}-A_0)\), using three complete A cycles.
* For \(i\ge5\), \(g(i,4)=A_i-A_{i-5}-8\).
* For \(i\ge2\), \(g(i,3)=A_i-A_{i-2}-6\).

Use \(g(0,4)\), the ten four-cycle starts 5, 10 through 50, one more at 53, and the 55 three-cycle starts at the odd indices 55 through 163. Every end lies within 720 gaps. Summing the 67 excesses cancels all unknown local durations except one positive overlap. The sum is \(425-88-330+A_{50}-A_{48}>7\). **At least one enclosed interval lasts over \(7/67\) credit longer than the enclosing one.** With 716 gaps the [shorter list](WINDING.md) similarly gives a sum \(3+A_{45}-A_{44}\) over 68 comparisons. The corresponding bounds with a possible error \(e\) per complete cycle replace 7 by \(7-425e\) and 3 by \(3-429e\).

For equal steps locally there is also a single example. Between \(A_0\) and \(A_{720}\) the path can pass from \(B_4\) to \(B_{717}\). The B interval exceeds the A interval by
\[
 713\frac{431}{165}-720\frac{433}{168}=\frac{7771}{1155}
\]
credits. The conclusion depends on the clock interpretation. It excludes any model in which 197 maximizes proper time between all the compared endpoints. In Minkowski spacetime an inertial 197 has a rest frame in which its own elapsed time is the coordinate interval. Any future causal journey between the endpoints accumulates at most this interval, since \(d\tau\le dt\) in units with light speed one. A curved spacetime can have free paths that do not maximize proper time over long intervals.

## 2b · Which comparisons must a description preserve?

Use the first issues of dispatches 120 through 840 in the two longer openings. In the first four use dispatches 120 through 680. In order along the route, the stations are 197, 198, 193, 32, 641, 896, 769 and 774. Every comparison below concerns these marks, the original matched chains and the two endpoint durations. No time, angle or range was measured for the other six paths independently.

The [reader](geometry.py) walks the original bytes by directed payment ordinal, checking the payloads. At every retained start and for every later station along either direction, it finds the first reachable mark whenever it lies in the window. It verifies 31,332 such chains per shorter opening and 40,292 per longer one. Stations \(h\) contacts apart need at least \(h\) lane changes. A shorter connection between an interior pair would shorten the [unique shortest route](BOUNDS.md). Each comparison is attained by the direct chain.

Number the stations by \(s=0,\ldots,7\), and set \(b=(431/165)/(433/168)\). Use coordinates only as witnesses. In units of one uniform A step, assign
\[
 t_{s,i}=b(i+\epsilon_s/2),\qquad x_s=sd,\qquad d=3b/7,
\]
where \(\epsilon_s\) is one for an odd station address and zero for an even address. Other spatial coordinates vanish at the marks. At separation \(h\) the possible differences in units of \(b/2\) have the parity of \(h\). The earliest reachable difference is \(h\). The preceding difference is \(h-2\). For \(1\le h\le7\),
\[
 h-2 < 6h/7 < h .
\]
Thus Minkowski chronology at the assigned points reproduces the order **in both directions**, even if every incomparable pair of these marks must be spacelike. This latter requirement is stronger than treating missing contacts as unknown. The argument does not embed every individual issue and receipt between marks.

## Two realizations with the same observations

**Motion in a flat chart.** Keep stations 1 through 7 at rest at their assigned coordinates. Between marks let 197 travel in a circle with constant speed \(v=\sqrt{1-b^{-2}}\) and radius \(bv/(2\pi)\), starting at the origin and completing one circuit in coordinate interval \(b\). It returns to the origin at every mark. Its proper duration per step is \(b\sqrt{1-v^2}=1\), and 774's is \(b\). The circular motion is a possible interpolation, with nonzero proper acceleration. No observed circuit is claimed.

**Free clocks in a static curved chart.** Keep all stations at rest. Multiply the Minkowski metric by \(\exp(2\phi)\), with
\[
 \phi(x,y)=-\log b\,\left(\frac{\sin(\pi x/d)}{\pi x/d}\right)^2
            +\kappa\frac{y^2}{d^2+y^2}.
\]
Take the smooth value at zero. The positive factor preserves the causal cones. Its square root is \(1/b\) on 197 and one on every other station. All eight durations agree with the first construction. The spatial gradient vanishes at each station. In this static chart \(\Gamma^i_{tt}=\partial_i\phi\) for spatial \(i\), so all eight stationary paths are geodesics. No gravitational field equation or material source has been imposed.

**How a released probe would tell the difference.** Varying \(\kappa\) preserves the readings on all eight stationary paths, even for arbitrarily many returns along the line. Release a probe at rest a small transverse distance away from one station. Initially \(d^2y/dt^2=-\partial_y\phi\). To first order in the proper separation \(Y\), with the station's proper time \(\tau_s\), this gives
\[
 \frac{d^2Y}{d\tau_s^2}=
 -\frac{2\kappa}{e^{2\phi(x_s,0)}d^2}Y+o(Y).
\]
Here \(Y=e^{\phi(x_s,0)}y+o(y)\) and the first derivatives of the metric vanish at the station. Opposite signs of \(\kappa\) therefore predict opposite relative accelerations. A free probe near 774 in the flat example can keep a constant separation. The [metric theorem](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) requires clock information through every event. Even eight complete paths on one line leave this transverse comparison missing.

A physical test would need independent evidence of transverse separation, initial relative rest and release, plus a reading sensitive to the subsequent separation. A change in the [waiting time of a paid walk](LOOPS.md) alone cannot establish those premises. Run `python -IBS geometry.py` here for the order and interval checks. The geometric examples are explicit alternatives to distinguish, with no inference of Einstein gravity or a measured proper-time unit.
