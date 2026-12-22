# Angular records on one icosahedral chart

Two independent simulated observers fit signed spin counts using only physical port addresses **0, 1 and 4**. The fits predict nine held port readings and eight additional analyzer directions. With a circular launch, the first material fits a physical dipole. In the second, the closest physical dipole misses the twelve-port signed means by at least **0.55924 and 0.55932 RMS**, at simultaneous 99% coverage. The second material follows the inequivalent three-dimensional icosahedral representation \(3'\). Both observers use the same physical coordinates and address labels. [Counts, coordinates and released bookings](results.json) · [Exact angular branching theorem](../../../../../Lean/Screen/A5AngularMultiplets.lean)

| Circular launch | Fitted angular component | Largest held port error, labs A / B | Largest held off-grid error, labs A / B |
| --- | --- | --- | --- |
| Sector 0, port 3 | Dipole \(3\) | 0.00887 / 0.00370 | 0.00489 / 0.00225 |
| Sector 1, port 1 | Sampled harmonic cubic \(3'\) | 0.00575 / 0.00356 | 0.00292 / 0.00439 |

Errors are absolute differences of signed outcome means, rounded up. Each simulated observer uses the recorded level-13, cell-0 public tape on fresh stocks. The two tested ports each had 18 incident bookings, of which 9 and 5 were active. The aligned real preparation replays the archived launch and the circular preparation challenges the same tape. Each setting uses 65,536 independent positive, zero or negative outcomes. The signed mean is the positive fraction minus the negative fraction. The 160 signed means share a 99% Hoeffding radius of 0.017793, rounded up. Each held prediction also carries its three fitted input errors, weighted by the absolute interpolation coefficients. [Archive excerpt](../../nucleons/archive_cell.json) · [Reader, inference and controls](__main__.py)

Let \(u_p\) be the normalized physical port directions and \(v_p\) their normalized golden-conjugate coordinates. Both arrays have frame operator \(4I\), and \(u^Tv=0\). The port Gram matrix obeys \(P_3(u_p\cdot u_q)=v_p\cdot v_q\) for \(P_3(t)=(5t^3-3t)/2\). The sampled cubic therefore has rank three and is orthogonal to every physical dipole. The exact \(A_5\) branching of the seven-dimensional degree-three harmonic space is \(3'\oplus4\). The signed findings use this odd angular response. The even quadratic address data span the same six-dimensional space in either frame. [Angular multiplet theorem](../../../../../Lean/Screen/A5AngularMultiplets.lean) · [Independent harmonic basis and detector checks](test_angular.py)

Off the twelve ports the second analyzer explicitly uses \(a(n)=\sum_p P_3(n\cdot u_p)v_p/4\). It measures spin along \(a(n)/|a(n)|\) with probability \(|a(n)|\) and otherwise records zero. The eight supplied strengths range from \(1/3\) to 0.84780, rounded up. Agreement on those directions tests this detector. Four cubic components are invisible on all twelve ports. For example \(xyz\) vanishes at every port and reaches \(1/(3\sqrt3)=0.19245\) at \((1,1,1)/\sqrt3\). Port observations alone leave its off-grid coefficient undetermined.

On both materials the archived real launch has identically zero signed mean for every analyzer. Native \(Q_p=0\) turns preserve a real symmetric density matrix, and the signed effect \(i\widehat a\) is purely imaginary and antisymmetric. The largest observed signed port mean had magnitude 0.00672, rounded up. Individual zero-outcome frequencies vary with direction even on this null. The experiment identifies an angular pattern of these measured polarizations. Spacetime spin, natural off-grid detectors and a propagating mode require separate source and transport measurements.

From the RER root run

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.assignments.angular --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/assignments/angular
~~~

