# Two clock averages can fix the whole release profile

**Middle sends two radial signals in each direction. The two return times and an average of local clock ratios on each side suffice under two entropy bounds.** The same implication works with calibrated event counts. Neither a measured pull nor an angular trajectory enters. Equality between the two averages decides the radial law. Their common value separately tests its strength.

[Lean implication](ThreeRims.lean) · [Forecasts](middle_clock.json) · [Calculation](middle_clock.py) · [Direct metric tests](test_middle_clock.py) · [Sharp error bounds](middle_error.md)

## 2a · Which records would decide the test?

Use [the same compact pulse and blank](pulse_curve.md). D weighs E from the stress. C reads the matter entropy response on enclosing regions. Their weighted entropy difference is \(\pi E\,\Delta(1/q)\), \(q=\sqrt{1-r^2}\). Fix the entropy per proper area η independently and predict \(T=E/(4\eta)\). Assume a smooth stationary spherical exterior on these trials, with areal radii \(u=1/4,w=3/8,v=1/2\) in unit de Sitter horizon units. Inner, Middle and Outer hold these radii. Use separate copies for disturbing measurements.

Middle sends tags with proper separation \(.005 q_w\) to each end. Use reference chart labels −.195 and −.190 only to check [the empty time window](../row_27/pulse_window.md). Subtract the measured turnaround, including its change under the drive. Write H for half the corrected round trip on Middle's clock. Along that band sample a stationary receiver at r. It records its arrival spacing divided by Middle's emission spacing, Z. Use each observer's own written intervals or modular time calibrated to them. No common origin is required. Stable clock factors cancel in log changes. Matching *areal* station labels across preparations is essential.

For each band let \(J=\int dr/q^2\), \(C=1/(r q^2)\), \(p=1/[q^2(1+10/C)]\), and \(L=\int p\,dr\). Sample r on the blank with density \((p+1/q^2)/(L+J)\) per unit r. Blank radial light delay gives the sampling coordinate \(|dr|/q^2\). With δ a right derivative at fixed label, the reading is
\[
 P=(J/L)\,\delta\log H+(1+J/L)\,\mathbb E[\delta\log Z].
\]

| Band | Last reference echo | Echo multiplier | Spacing multiplier |
|---|---:|---:|---:|
| Inner to Middle | .087632 | 3.796782 | 4.796782 |
| Middle to Outer | .120155 | 4.521225 | 5.521225 |

Both prompt echoes fit before .13. The later outer return leaves .009845 reference time units for turnaround, overhead and changes of the flight itself. Subtracting a measured delay cannot restore a flight that left this window. Retain losses and check response to missed tags. One random station per repeat estimates the integral. A fixed set of stations needs an independent bound on interpolation error. The spacing and echo errors enter with the two displayed multipliers. Include calibration, turn, loss, sampling and derivative errors. [Uniform acceptance](fair_markers.md) protects untouched stored comparisons but can change intervening records. On the [24-holder guide](../row_27/middle_guide.md), the earliest return and the average of later returns behave differently.

## 2b · The implication

Write \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\), \(N_0^2=F_0=q^2\). Choose the static coordinate unit by \(N(w)=q_w\) on each trial. Assume common clock, null propagation and free release geometry. Set
\[
 n=\delta\log N,\quad m=-r\,\delta F/2,\quad
 D=-r^2\delta(d^2r/d\tau_{\rm body}^2),\qquad R=n+(C+10)m .
\]
Thus \(n(w)=0\). Null timing gives \(H=q_w\int dr/(N\sqrt F)\), \(Z=N(r)/q_w\). Hence
\[
 J\,\delta\log H=\int (Cm-n)\,dr/q^2,\qquad
 P=\int pR\,dr/L .
\]
This uses only interval comparisons. The weights were chosen on the blank so the two terms involving n leave coefficient p.

Assume [the physical small-ball bounds](three_rims.md) at rest and radial speed \(3/5\), that is \(U=(5n_0+3e_r)/4\) with rest unit vector \(n_0\). They mean that the first change of matter entropy plus η times the **whole boundary area at fixed proper volume** is nonpositive at leading order in each frame throughout this empty collar. Use the same subtraction, negligible exterior matter term and small-ball errors as there. A [regular local calibration](collar_area.md) of one scalar per frame would give both bounds as equalities. The bounds imply
\[
 m'\ge0,\qquad 25m'+9(D-m)/r\ge0.
\]
The kinematic release identity \(D/r^2=q^2 n'+2m/q^2\) gives
\[
 R'=C[m'+(D-m)/r]+10m'\ \ge\
 (10-16C/9)m'\ \ge\ (326/135)m'\ge0 .
\]
The last bound uses \(C\le64/15\). The choice 10 in the detector leaves a positive margin above \(1024/135\). It has no role as a coupling.

For the two readings \(P_i\le R(w)\le P_o\). Equality of the means with strictly positive weights forces R constant throughout. Then \(m'=0\), \(D=m\), and
\[
 \boxed{D=m=\frac{P_i}{10+C(w)},\qquad 10+C(w)=2162/165.}
\]
Equality alone permits every signed constant m, including zero and repulsion. Attraction requires a positive common reading. In particular **\(P_i\ge(2162/165)T\) and \(P_o\le(2162/165)T\)** suffice. [Lean](ThreeRims.lean) checks the weight identities, growth inequality and implication from the two primitive increments. The geometric and small-ball formulas are hypotheses. With finite uncertainty [the error theorem](middle_error.md) bounds an interior mean release. The two signs alone cannot bound unresolved local spikes.

## From a change of entropy to a geometric response

The first test is equality of the two means, without using E. If it passes, then \(\delta V_{uv}=4\pi m\,\Delta(1/q)\). At fixed proper volume an enclosing ball's area change is \(-2q\,\delta V/r\). Consequently the [difference of the two weighted entropy residuals](shell_readout.md) is exactly
\[
 R^{\rm ent}_v-R^{\rm ent}_u=\pi(E-4\eta m)\,\Delta(1/q).
\]
Equal residuals therefore force a nonzero geometric response for \(E>0\). Conversely comparing the independent clock reading with the predicted strength tests this difference. Neither operation fixes an additive common residual or supplies η. Using the clock result to set η would lose the unfitted strength test.

| Prepared width | E | Required ηP on both bands | Held η times log-spacing slopes at Inner and Outer |
|---|---:|---:|---:|
| 1/80 | 14.202166 | 46.522854 | −4.131539, +1.549327 |
| 1/160 | 28.404333 | 93.045708 | −8.263079, +3.098654 |

The held endpoint ratios use \(n(r)=(C(w)-C(r))T\). Endpoints have zero measure in the integral. [Angular landings](two_launch.md) and the [shape of a light beam](../row_27/pencil_shape.md) supply separate checks. These are conditional first variations in a stationary band. They do not describe a full two-body trajectory.

## Alternative using counted events

Use the same two sends with separation \(\Delta q_w\). At each station count unique events between the arrivals and keep counting for **10 r q² times the blank received interval** on that local clock. Freeze this additional proper duration on the driven arm. A gate with a fractional count needs a calibrated realization. The observer can count the two bins separately and weight them. If the effective event density per unit proper four-volume including efficiency is \(\rho(r)>0\), unchanged under the drive and stationary, the mean combined count is
\[
 4\pi\Delta\int r^2\rho(r)\,[N+10r q^3]\,dr/\sqrt F .
\]
Divide its derivative by the blank **between-only** count. The answer is the mean of R with weights \(r^2\rho(r)\). The same proof applies for any such weights with full support. No numerical value or uniformity of the density is needed. This uses the causal-set correspondence of [order and number](https://arxiv.org/abs/1903.11544) as a testable assumption on a named population. [Raw commits](diamond_capacity.md) fail a related calibration.

A detector drift \(\delta\log\rho=(10+C(w))T/(1+10/C)\) on an unchanged geometry fakes both counts exactly. The clock test then gives zero. Conversely, [one changed observation](return_clock.md) can reverse a charge delay with the same contacts. Test both the detector and its clock.

**What is still open on v4?** The compact scalar field and its thermal preparations are supplied. The [shared information bound](local_ceiling.md) concerns two colour regions. It has yet to be connected to the proper areas of the two frames on this source. The [fixed-optics control](../row_27/lapse_survey.md) passes three area comparisons while changing free fall. Neither the physical small-ball signs, the two calibrated means on this pulse nor the independent area gain have been obtained. The law and the grades remain unchanged.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.middle_clock` at repository root.
