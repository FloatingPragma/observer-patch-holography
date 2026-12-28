# A two-aperture sign test without a fitted mass scale

An observer who can identify the four ordinary source placements can sort repeated optical measurements into two balanced sets. Take placements 0 and 12 equally often for the first set, and 4 and 8 equally often for the second. Each individual source moves equally often in the two sets. The [earlier aperture calculation](../profile_reading/README.md) gives a stronger prediction when each relocated grant keeps its own positive ordinary mass and the two moves occupy disjoint radial intervals. The two grants can have different masses.

On that calibration, **both individual shear variances increase in the first set, yet the variance of a linear combination of the same two readings decreases**. Equivalently, the determinant of the difference of the two covariance matrices is strictly negative. The prediction requires no fitted mass, value of Newton's constant or numerical shell radius. It requires an independent *ordering* of proper radii, a common linear weak-lensing response at each aperture and a way to identify the mixtures. This concerns the matched source preparations. The query used to identify a preparation can itself perturb a later optical detector.

The equal-mass premise also has an independent observer test. Place a
motion probe outside all four endpoints at the same measured radius in
matched repetitions. In the spherical ordinary-source approximation, the
change of its mean inward acceleration when toggling one move alone is
\(C(m_{\rm far}-m_{\rm near})\), for one common positive \(C\). If the other
sources are controlled, equality of those two outer readings establishes
equality of the endpoint masses without fitting \(C\). Repeat for the other
move. A correlated excess source or pressure response would enter this
same outer comparison and would have to be controlled. Four enclosed
*funding* units on each arm have already been verified. For measured
\(|\Delta a|\le\epsilon\), the mass-difference bound is \(\epsilon/C\),
which needs an independent lower bound on \(C\) to use in mass units.
The outer motion readings and their precision remain to be measured.

### Why the two source moves have different optical signatures

Use the thin, cold, spherical-shell calibration of the aperture experiment, or its linear orientation average. Let the calibrated impact parameters satisfy \(0<b_1<b_2\). Both are inside both moves. In order of increasing proper radius the source endpoints are \(R_4<R_5<R_6<R_7\), with \(b_2<R_4\). The subscripts identify contact shells whose *physical* order needs independent verification. Let \(p=(p_1,p_2)\) be the change produced by the nearer move (4 to 5), and \(q\) the change for 6 to 7, in the scaled observations \(\pi b_i^2\Delta\Sigma(b_i)\).

Put \(t=b^2\), \(z=1/R^2\) and \(c=\sqrt{1-tz}\). The negative of the scaled shell reading per unit mass is \(F_t(z)=(c+c^{-1}-2)/2\). Moving outwards gives a positive increment proportional to \(F_t(z_{\rm near})-F_t(z_{\rm far})\). At every interior point,

\[
 F'_t(z)=\frac{t^2z}{4(1-tz)^{3/2}}>0,\qquad
 \frac{F'_{t_2}(z)}{F'_{t_1}(z)}
 =\left(\frac{t_2}{t_1}\right)^2
 \left(\frac{1-t_1z}{1-t_2z}\right)^{3/2}.
\]

The fraction on the right increases strictly with \(z\). Cross multiplication at \(z<w\) leaves \((t_2-t_1)(w-z)>0\). By the Cauchy mean value theorem, each finite move has an aperture-response ratio equal to the derivative ratio at some interior point of its interval. The nearer interval lies entirely at larger \(z\). Therefore \(p_2/p_1>q_2/q_1>0\). No assumed numerical spacing of the four source shells enters this comparison.

For the orientation-averaged experiment, first average the paired readings over directions within each placement. Individual rays can otherwise contribute a different covariance on each placement. The diagonal-minus-off-diagonal covariance of those setting means is \(D=(pq^T+qp^T)/2\). Its two diagonal entries are positive. Its determinant is \(- (p_1q_2-p_2q_1)^2/4<0\). For example, choose any coefficient strictly between the two response ratios. The contrast “second reading minus that coefficient times the first” has a variance change equal to a product of opposite signs. A fixed offset in either channel cancels. Independent fixed positive gains multiply the determinant by a positive factor and preserve all three signs. Matched independent detector noise with the same covariance in both mixtures also cancels in expectation. [Checked derivative, slope and determinant identities](ShellContrast.lean)

**Scope of the test.** Grant conservation in the journals measures resource units. Equality of ordinary gravitational mass across each move and the thin-shell optical response are physical premises. Unequal endpoint masses can cancel a signal at one aperture, as the earlier calculation demonstrates. The total observed shear can also include other correlated sources. A disagreement with the predicted signs would test this joint ordinary-source description before attributing the residual to excess gravity. A measured galactic excess profile remains a distinct requirement of OW-19.

A [four-aperture test](four_apertures/README.md) removes the equal-mass condition for the two opposite variance changes in signed combinations. It allows four independently weighted, radially ordered bands. The individual aperture signs can then vary.
