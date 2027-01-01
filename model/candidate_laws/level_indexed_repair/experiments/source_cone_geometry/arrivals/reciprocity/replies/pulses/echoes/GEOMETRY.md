# Can 197 be inertial if the two dials measure proper time?

**A straight inertial path for 197 in flat spacetime is incompatible with the proposed common credit unit.** This statement allows arbitrary motion of 774. It needs no common date for the two clocks. It treats the ordered payments as causal and the measured whole-cycle totals as durations along the respective paths. The latter identification is a hypothesis.

Both a moving clock in flat spacetime and free clocks in curved spacetime can realize the sampled order and these durations. A sideways release would distinguish predictions left open by the timing data. These are comparison models for [level-indexed repair v0.1](WINDING.md). The final law remains open.

[Counting all the signals between these marks](TRAINS.md) tests a way around missing rapid motion.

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

## 2b · How much motion would Minkowski spacetime require?

A local instrument on 197 could test a prediction of every realization in a single Minkowski chart, even if it cannot see 774 move. Take light speed one in the comparison model. Let \(q\) denote coordinate time per unit proper time at 197 in a static chart with both clocks at rest and 774's rate set to one. In a static metric this is the ratio of the lapse at 774 to that at 197. Here we retain the positive causal comparisons. We leave travel and handling free and make no demand that a missing comparison be spacelike.

| Proposed proper durations | Exact open interval for static \(q\) | Lower limit on accumulated proper acceleration in Minkowski spacetime |
|---|---|---:|
| Count each receipt between marks | \((1746/1739,1846/1805)\) | 0.17939 |
| Spread each cycle uniformly | \((713b/720,720b/713)\) | 0.17025 |
| Keep only the two cycle totals | \((213\cdot431/(212\cdot433),427\cdot431/(414\cdot433))\) | 0.02469 |

The last column is dimensionless, rounded down. It applies to 197 over the window of 720 gaps, for any motion of 774. Each row makes a different clock assumption. No accelerometer reading was used.

**Limits from the books.** With both local origins zero, the dates \(q A_i\) and \(B_j+c\) must satisfy
\[
 \max_{0\le i\le716}(q A_i-B_{i+4})<c<
 \min_{0\le j\le717}(q A_{j+3}-B_j).
\]
In both longer openings the raw interval from \(A_{21}\) to \(A_{696}\) counts 1,739 receipts. The enclosed interval from \(B_{25}\) to \(B_{693}\) counts 1,746. In the reverse direction \(B_{11}\) to \(B_{718}\) counts 1,846 and encloses 1,805 from \(A_{14}\) to \(A_{714}\). These give the first row's bounds. The reader checks all comparisons weakly at each endpoint and strictly at an interior point. Mixing dates gives the whole interior. The second row follows from the [uniform bound](BOUNDS.md) and the third from the [phase bounds](WINDING.md) with ratio \(431/(433q)\).

**A bound independent of frame.** Write \(L\) for the left limit in the relevant row. In every inertial frame 197 must reach a Lorentz factor greater than \(L\). The first two rows each give an enclosing interval at 197 with an enclosed duration at 774 equal to \(L\) times its own. For the third, the 67 enclosed durations sum to \(213\cdot431\) and the enclosing durations sum to \(212\cdot433-(A_{50}-A_{48})\). At least one ratio exceeds \(L\). In any inertial frame the enclosing coordinate interval must exceed the enclosed proper duration, since the connecting chains take positive coordinate time. Divide by the enclosing proper duration to bound the mean Lorentz factor of 197 on that interval.

The lower limit is sharp for the **peak Lorentz factor** over all flat realizations and choices of frame with the stated positive comparisons. For any interior \(q\), keep 774 at rest. Choose feasible dates and extend them to all intermediate station marks in order. This is possible by [insertion](BOUNDS.md). Pick the station spacing so small that all required comparisons between stations are timelike. Between successive marks let 197 complete a circle at speed \(\sqrt{1-q^{-2}}\) with period equal to that coordinate gap. Use the same initial tangent each time so velocity is continuous. This gives exactly the chosen proper gaps. The same dates also admit the free static construction above with \(q\) replacing \(b\) and the new spacing. These witnesses need only the marked events. No optical path, force law or spatial resolution was supplied.

**A local test.** Apply the [accumulated acceleration bound](../../../../../../paired_ticks/BOUNDS.md) to the interval on 197. Here the input to the bound comes from the two endpoint books on a funded route. Write \(V=\int|\boldsymbol{\alpha}|\,d\tau\) for integrated proper acceleration on 197, counting any jumps by their rapidity. In the rest frame halfway along the four-velocity curve by its length, the peak Lorentz factor cannot exceed \(\cosh(V/2)\). Thus \(V>2\operatorname{arcosh} L\). This gives the table. We make no claim that this acceleration bound is optimal. With error at most \(e\) on every full cycle, the third lower ratio becomes \(213(431-e)/(212(433+e))\). It exceeds one only for \(e<7/425\).

**Why sampling the acceleration at every mark would miss it.** In each coordinate gap rescale time to \(t\in[0,1]\). Give 197 a sideways velocity \(v f(t)\) where \(f\) is smooth, vanishes near both ends, has \(f(1-t)=-f(t)\) and has magnitude one except on a set of length less than \(1/q\). Keep \(|f|\le1\). This returns to the same point. The proper fraction
\[
 \int_0^1\sqrt{1-v^2 f(t)^2}\,dt
\]
is one at \(v=0\) and below \(1/q\) at \(v=1\). Some strictly subluminal choice gives the required fraction. Repeating this excursion on arbitrarily many equal subdivisions preserves the fraction, shrinks the spatial extent and multiplies \(V\) by the number of excursions. The flat and free static examples give zero acceleration at every mark. The flat example has no finite upper limit on the accumulated amount across these choices.

An independent upper limit on \(V\) below the table's threshold would exclude even accelerated motion in Minkowski spacetime under the chosen clock assumption. It needs a record covering the gaps or an independent bound on missed turns. A clock conversion error remains an alternative to curvature. Neither a sum of payment delays nor the motion in the example supplies such an instrument.
