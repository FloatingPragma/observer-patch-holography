# Which echoes see the compact pulse?

**A colour-3 tag tests the same launch used to measure the pulse moments.** The first return keeps its time and strength. Two writes later the return probability changes in opposite directions at the two neighbours. For the collective pulse even a nonlinear yes/no history on a fixed number of guide pairs loses sensitivity under angular refinement. A comparison drawing on the entire survey can behave differently.

[Receipt](mark_echo.json) · [Calculation](mark_echo.py) · [Checks](test_mark_echo.py) · [Pulse normalization](mark_limit.md) · [Clock criterion](gate_ratio.md)

## 2a · The two neighbours of D1545

Use the [signed launch](signed_marks.json) of width 1/80 on E and D, 3088 holders each, with N=960 sweeps per delay unit. This is a prepared guide experiment with fixed compensating exterior and the supplied phase and timing controls. At sweep 360 the pulse is centred on the four taps starting at 1542. The two-mark amplitude matrix there is
\[
 A=\sqrt\pi\sum_k g_k(F^{360-k}E)(F^{360-k}D)^T ,
\]
where F is one path's sweep. Each arm has at most one colour 2. We need only the relative sweep powers through 13, including the next sweep. Directly,
\[
 b=\|A\|^2=.14487294,\qquad M_N=-N\,\mathrm{Im}\langle A,F A F^T\rangle=27.62438661 .
\]
The [terminal agreement measurement](six_marks.py) on fresh copies gives the same cost and the central moment \(E_N=M_N/2=13.81219330\) by symmetry in the supplied time coordinate. This comparison precedes any marker disturbance.

Take the [two fair injections](fair_markers.md) and the [reply protocol](../row_27/middle_guide.md) on D. Measure writes relative to sweep 360. Use distinct trials for each relay and stop. For D1544 start at s=0 and for D1546 at s=1, when the next contact faces that relay. At s and s+2 D1545 independently and fairly chooses 1 or 2 and interchanges it with 3. The relay tests for 3 at s+1 and s+3, clearing a first hit to 1. Only after two hits leave the second 3 for a reply, or erase it to 1 on a control arm. Miss histories agree across settings. Compare D1545's terminal frequencies of 3, enabled minus disabled, over **all** trials.

Both hits cost 1/16 in probability on either side, since each fair injection and each leading exchange costs 1/2. On those histories the only surviving marker must wait through the next outward turn then cross the link. The first return is at s+5 and costs another factor 1/4. The next stop requires staying one extra turn. The first three contrasts are
\[
 1/64,\qquad 1/128,\qquad 1/256+\frac{\xi}{1+\xi b}\,a .
\]
Here \(\xi=t w_j\) on angular pair j of the collective launch. At unit weight and t=1 the last rate is .00390053329 on the left and .00393099250 on the right. The respective slopes a in ξ at zero are −.00000654491 and +.00002832701. Errors below .0000028 per contrast resolve both shifts against the blank at unit load. Distinct terminal trials give the three rates. Their sum has no arrival-probability interpretation.

The replay computes the full effects on the blank and every position of a single 2 in a 24-site neighbourhood. Its edges lie outside the eight-write dependence cone. Marks beyond it give the blank rate. The blank and A cannot interfere since E is untouched. The first two echo effects are scalar, and for the last one subtract the blank effect before contracting with A. A separate propagation of the 2 and 3 positions checks the two slopes.

## 2b · A sharp restriction on an early-return survey

Use the [collective product](mark_limit.md#the-actual-collective-launch) with one **hidden** fair sign for all directions. Consider any event using a specified set of pairs, including an independent probe, local clocks, feedback and arbitrary processing within that set. Allow a random set chosen independently of the drive. Assume identical controls on both arms and no additional influence from unobserved pairs. The experiment can be different at every resolution.

On each touched pair j put \(a_j=w_j b_j\) with \(b_j=\|B_j\Omega\|^2\). The two branches there are proportional to \(|0\rangle\mp i\sqrt{t a_j}|1\rangle\), where 1 denotes its normalized packet. Define
\[
 D=\sum_j a_j,\qquad B=\sum_{i<j}a_i a_j .
\]
For every event the probability obeys the following bound uniformly in \(t\ge0\).
\[
 |P(t)-P(0)|\le t\frac{D+\sqrt{D^2+4B}}2
 \le t\frac{1+\sqrt3}2 D .
\]

Indeed, averaging the sign leaves two unnormalized pure components, even and odd in the number of occupied pairs. Write o for the odd probability and u for nonempty even probability. After subtracting the blank the odd block has positive trace o. The even block on the blank and its orthogonal remainder has trace −o and determinant −u. The total positive trace is \((o+\sqrt{o^2+4u})/2\), the maximum absolute change over all binary effects. The counting law has independent probabilities \(t a_j/(1+t a_j)\). Thus \(o\le tD\) and \(u\le t^2 B\), with equality to leading order. This gives the sharp slope over unrestricted effects. The maximizing projector need not be a local detector.

A conditioning event with effect \(pI\) on the preparation code leaves the bound unchanged even at very small \(p>0\), since the accepted yes effect divided by p lies between zero and identity. Counting costs grow. More generally let C denote acceptance and Y denote an accepted yes. If the blank conditional rate is y, the operator \(Y-yC\) lies between \(-yI\) and \((1-y)I\). Its mean change is bounded as above by adding \(yI\). Divide by the new acceptance probability to bound the change of conditional rate. A vanishing, source-dependent acceptance can therefore spoil the conclusion.

For a [deadline fraction](gate_ratio.md) λ, a nonzero fractional change of the leading cone probability with a finite positive blank coefficient requires a change of order \(t\lambda^2\). Here b stays bounded. The change divided by \(t\lambda^2\) vanishes whenever the touched weight is \(o(\lambda^2)\). This covers taking the guide limit first at fixed deadline and then shrinking it. It also covers a fixed number of pairs at \(\lambda\ge c/N\) for fixed c>0 when \(N^2\max w_j\to0\). For example, with \(N^4\) equal pairs at N=960 the one-pair slope is at most \(1.706\times10^{-13}\), while the summed sweep price retains slope \(M_N\).

This rules out that local gate as a source of a nonzero limiting optical coefficient. A collective measurement, external influence on the clocks, a smaller deadline without a resolution bound, or source-dependent activation changes the test. In particular the probability of seeing any occupied pair across the **whole** menu has slope \(\sum w_j b_j\). Neither the guide labels nor their turn intervals have been identified with the physical rim and its proper time. The bound uses this signed launch directly. Convergence of other launches on fixed tests need not be uniform after division by a shrinking gate probability.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_echo` from the repository root.
