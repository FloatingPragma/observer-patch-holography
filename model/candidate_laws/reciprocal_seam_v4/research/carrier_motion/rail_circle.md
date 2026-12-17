# Can light distinguish two proposed clock laws at four writes?

[Test of the individual home currents](rail_transfer.md#does-a-single-home-give-the-optical-clock) · [Dating the four marks](rail_elapsed.md) · [What selects the expanding branch?](rail_branch.md)

**2a · The observer comparison.** Use G visits **0, 3, 6 and 9**, dated separately by [P and Q](rail_clock.md). For the four selected visits, labelled in order \(0,1,2,3\), measure the four ordered current correlations \(K_{01},K_{23},K_{02},K_{13}\) on matched optical copies. Predict
\[
 D=\sqrt{\left|\frac{K_{01}K_{23}}{K_{02}K_{13}}\right|}.
\]

| Assumption for the optical clock | P prediction | Q prediction |
|---|---:|---:|
| Angular time \(2\arctan((s-s_*)/T)\) | 3.94188–4.05635 | 3.94505–4.05963 |
| Fixed modular interval, direct rate \(2\pi\) | 7.65287–7.94336 | 7.66154–7.95238 |

These are predictions. The clock records supply dates. The optical correlations have yet to be measured. Do not generate the four correlations from the date formula being tested.

[Calculation](rail_circle.py) · [Predictions](rail_circle.json) · [Checks using circular chords](test_rail_circle.py) · [Proof](../../../../../paper/tex_fragments/OBSERVER_VOLUME_HISTORY.tex) · [Two-echo comparison](rail_expansion.md) · [Inside view](rail_history.md)

## Why the total angle is a physical assumption

Let \(s\) be proper time on the chosen clock and \(d\eta=C\,ds/a(s)\) on a unit-curvature sphere. The proposed map \(e^{i\eta}=(2C+iAs)/(2C-iAs)\) is a parametrization of the circle minus a point. Differentiation gives \(T=2C/A\) and
\[
 a(s)=\frac{C^2}{A}+\frac{As^2}{4},\qquad
 \frac{a''}{a}=\frac{2}{T^2+s^2}.
\]
This is a specific accelerating model with a bounce and a total optical angle \(2\pi\). If \(s\) is an arbitrary label, the parametrization on its own has no such consequence.

In global de Sitter geometry the scale is \((C/\kappa)\cosh(\kappa s)\) and \(\eta=2\arctan e^{\kappa s}-\pi/2\). Its total angle is \(\pi\) on the unit sphere, and \(a''/a=\kappa^2\) is constant. The [global and conformal coordinates](https://arxiv.org/pdf/hep-th/0110007#page=5) specify this normalization. A flat expanding patch has a different optical range. In particular none of these global ranges is the coefficient \(2\pi\) in the normalization of a modular generator.

Antipodal identification requires a separate measurement. On \(S^3/\{\pm1\}\) the antipodal quotient closes great circles after length \(\pi\). If the proposed space is the Poincaré homology sphere \(S^3/I^*\), [its shortest translation has length \(\pi/5\)](https://arxiv.org/pdf/1302.6537#page=5). A polarization sphere by itself identifies no spatial positions. Test the identification by matched image paths and their delays, including any polarization transport. A local angular clock does not settle that comparison.

## Why four marks suffice

Use a projective optical coordinate \(u\), equal to \(\tan(\eta/2)\) in a circular chart. For the first proposal \(u\) depends linearly on \(s\) up to origin and scale. For global de Sitter it is a fractional linear function of \(e^{\kappa s}\). The interval current yields the latter form on its own optical line, conditional on transferring the calibrated modular flow.

All choices of projective frame give the same
\[
 D=\left|\frac{(u_2-u_0)(u_3-u_1)}{(u_1-u_0)(u_3-u_2)}\right|.
\]
A triple cannot distinguish clocks up to an unrestricted choice of projective frame. For four dates with successive positive gaps \(a,b,c\), the linear clock gives \((a+b)(b+c)/(ac)\). The exponential clock replaces every gap \(h\) in that expression by \(\sinh(\kappa h/2)\). It gives a strictly larger answer, since \(\sinh z/z\) increases for positive \(z\). The separation tends to zero as \(\kappa\) tends to zero. Both the unknown \(T\) and the origin drop out. The appointments used above have measured duration intervals. No equality of step sizes is presumed.

For a weight-one current with \(|K_{ij}|=g_i g_j/|u_i-u_j|^2\), each unknown gain occurs once above and below the line. Keep the same preparation, aperture and readout at each repeated mark. The gain must factor by mark. Arbitrary pair-dependent gains would let either clock fit. With 15% total relative error per correlation, including response and smearing, the largest change of \(D\) in either direction is a factor \(1.15/.85\). The enlarged intervals remain disjoint. Equivalently use ratios of independently measured optical chords with the same projective calibration.

**2b · Scope.** Agreement with the exponential class permits several modular intervals, including a bounded interval. [A repeated echo](rail_expansion.md) tests the expanding branch within that class. [Overlapping observers](rail_overlap.md) need independent optical and duration records to make the result shared. An observation near four alone would also admit an ordinary linear optical clock. Neither result by itself determines a global spacetime or a gravitational response.

## Can the observer recover the optical coordinate from the comparisons themselves?

Yes, conditionally. The following finite test checks the weight-one current assumption on the whole list of distinct ordered writes. It also gives an inverse that requires neither the optical coordinates nor the gains.

On fresh copies take positive symmetric magnitudes \(|K_{ij}|\) with the same instrument for each incidence of a mark. Set \(d_{ij}=1/\sqrt{|K_{ij}|}\) off the diagonal and \(d_{ii}=0\). Let \(L\) be the last mark. For every \(0<i<j<L\) test
\[
 d_{0j}d_{iL}=d_{0i}d_{jL}+d_{0L}d_{ij}.
\]
This is Ptolemy’s identity with the unknown gain factors canceled. On four ordered marks it uses six pair readings. Any two-gain law \(d_{ij}=\lambda_i\lambda_j(u_j-u_i)\) for \(i<j\), with increasing optical coordinates and positive factors, satisfies it by expansion.

**The test is sufficient as well.** The two endpoint lists alone give
\[
 h_i=d_{0i}+d_{iL},\qquad
 u_i=d_{0i}/h_i,\qquad \lambda_i=h_i/\sqrt{d_{0L}} .
\]
Substitution gives \(\lambda_i\lambda_j(u_j-u_i)=d_{ij}>0\) for each interior pair and directly at the endpoints. This proves the order, reconstructs every reading and yields the gains \(g_i=1/\lambda_i^2\). Any other increasing solution differs by an increasing projective change on the interval. Indeed send its two endpoints to 0 and 1. The ratio \(d_{0i}/d_{iL}\) then equals \(u_i/(1-u_i)\) times a common positive factor, which is the remaining projective freedom. The recipe uses \(2N-3\) distinct pairs for \(N\) marks. It reserves all interior pairs for prediction. This proof establishes the form of the measured magnitudes. Phase, field identity, spatial propagation, and the choice of proper unit require their own comparisons.

### What the simplest existing instrument actually gives

Test the hypothesis that the **unmarked material return amplitude** is this optical current magnitude. This is a control on the same guide, using the separate terminal electric histograms of [the G release](rail_motion.json). With G prepared again at the earlier mark and the same return operation repeated, the modulus at separation \(n\) is \(\sqrt{p_n}\), where \(p_n\) is the measured probability of return to G. This uses the same registered sequence of gates at each start. It assumes no equal elapsed time between writes.

For marks \(0,3,6,9\) the six pairs reduce by this repetition to lags 3, 6 and 9. P and Q separately give \(p_3\) near .1526, \(p_6\) near .1178 and \(p_9\) near .1339. The simultaneous errors are below .000229 each on the [material calibration](rail_motion.md). Substituting \(d=p^{-1/4}\) requires
\[
 \sqrt{p_3/p_6}=1+(p_3/p_9)^{1/4}.
\]
The left side is between **1.1360 and 1.1403**. The right side exceeds **2.0323**. The ratio of right to left exceeds 1.782 even after the errors. Since distorting every covariance by at most a fraction \(\epsilon\) changes this ratio by at most \((1+\epsilon)/(1-\epsilon)\), corrections greater than 28% would be required. No change of optical dates, exponential rate, or factorized gains repairs this interpretation.

This excludes the unmarked return amplitude as a direct weight-one optical comparison on this preparation. The instrument detects a returning charge at G. It does not test the independent paired field current of the continuum construction. The next experiment is to take the same six magnitudes on that optical channel at the four matched triggers. Hold the interior pair aside, predict it from the five endpoint pairs, then evaluate the four-date clock ratio only after the response law passes.

## A positive control on another v4 preparation

The [two prepared colour paths](../../openwave/row_28/guide_current.md) give a different comparison. These paths have 3,088 holders apiece and a supplied charge background. They are separate from the Level 202 G experiment. On each path, holders 1542 through 1545 report the signed terminal results on the two quadratures of a colour flip. Use fresh copies with the same calibrated phase reference. Sum against the launch weights \((1,1,0,0)/\sqrt2\) on one path and \((1,1,-1,-1)/2\) on the other. Call the two complex readings \(A,B\).

**2a · Count from the readings.** With no date supplied to the inverse, compute \(r=-iA/B\). For a common delay of \(n\ge2\) sweeps this is exactly \(n-1\) for even \(n\), \(n+1\) for odd \(n\). An odd integer answer therefore gives \(r+1\) sweeps and an even answer gives \(r-1\). The common central binomial factor cancels. [Proposition N.289](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=529) derives the rule.

The [reader](rail_lag.py) checks the stored [terminal probabilities](../../openwave/row_28/guide_current.json) and replays every admissible delay through sweep 770. It recovers all **769** of the delays from 2 to 770. Reversing both sign references or repeating the first profile on both paths fails at every delay. An absolute error of \(10^{-9}\) per sign probability would give ratio error below .166. These are computed probabilities and a required resolution, without a claim that a finite shot count attained it. [Results](rail_lag.json) · [Independent checks](test_rail_lag.py)

**2b · What can be compared.** The product \(AB\) measures the current on the same two paths. At four equal spacings of 256 sweeps, the two normalized sides of the chord identity are 4.003931 and 4.001964. Their fractional difference is below .000492. At spacing three it exceeds .17. Exact proportionality of chords to lag holds in the refinement limit. The proof of the inverse for the lag itself is finite. Each sweep corresponds to two local writes on these controlled paths.

Neither a measured sweep count nor a ratio close to four confirms the proposed circle. The experiment supplies equal sweep spacing. To evaluate the clock hypotheses at the G appointments requires a shared trigger, matched physical preparations and a proof of the optical current response on that comparison. An arbitrary assignment of the guide sweeps to G visits would choose the answer in advance.
