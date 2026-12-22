# Can one metric account for the hand and the measured motion?

**2a and 2b · A check that fails.** A spatially varying clock and signal speed can be combined algebraically into a candidate metric. Its simplest canonical scalar interpretation makes an additional prediction about recorded positions and rates. Tide's reports discriminate against that prediction at fixed detector gain. The check uses no fitted particle masses and no simulator coordinates.

[Drift comparison](metric.py) · [Numbers and receipts](metric.json) · [Independent noise check](test_panels.py) · [Exact rate contrast](CONTRAST.md)

## Clock and cone

Fix the supplied angular chart and conversion of matched origin writes. On a frozen constant patch a stiffness eigenvalue \(\lambda\) of \(G^TG\) has coherent phase per write
\[
 \vartheta=2\arcsin\left(\frac h2\sqrt{d^2\lambda+d m^2}\right).
\]
This follows from the unit determinant and trace \(2-h^2d(d\lambda+m^2)\) of the two shears and drift. The long-wave massless speed in the [wave units](WAVE.md) is d. At zero gradient the small-step rest frequency scales as \(\sqrt d\). Tide sets the local hand to this latter scaling. The pin scale is supplied and vanishes on the proved patch. A local homogeneous rest phase is not a measured mass of a travelling object.

Suppose the hand gives proper time up to common time calibration and the speed gives the null cone of an isotropic zero-shift metric. Set \(d_*\) to the area mean of d at each write for comparison. In a local chart the two candidate line elements are
\[
 g_o=-d^2dt^2+dy^2,\qquad
 g_h=\Omega^2 g_o,\qquad \Omega^2=d_*/d .
\]
The hand lapse \(\sqrt{d_*d}\) has the stipulated relative speed. Mean normalization gives agreement of both metrics at \(d=d_*\). The face hand uses three corner values and approaches the local setting in the smooth limit. This comparison gives the hand interpretation a fresh common normalization on each write. It tests its spatial dependence.

At a frozen reference rescale time by \(d_*\) and write \(U=-\tfrac12\log(d/d_*)\). Then \(g_h=-e^{-2U}dt_*^2+e^{2U}dy^2\). In a **hypothetical** isotropic three-space extension both first-order coefficients have magnitude 2. This is how one can insert the weak-field ratio \(\gamma=1\) through a clock choice. In a physical test this ratio has to account for measured light delay or bending relative to the potential inferred from motion, as in [Bertotti, Iess and Tortora's radio-link comparison](https://www.nature.com/articles/nature01997). Here the clock choice fixes the ratio algebraically. No independent source strength, radial ruler or free orbit was used.

## A further prediction from minimal coupling

In b spatial dimensions the minimally coupled scalar kinetic density in these coordinates is
\[
 \frac{\sqrt{|g_h|}(-g_h^{tt})}{2}(\partial_t x)^2
 =\frac{\Omega^{b-1}}{2d}(\partial_t x)^2 .
\]
Thus if the pin/edge positions and the rate are the scalar and canonical momentum in the same fixed calibration, drift per momentum is
\[
 A_b=d\,\Omega^{1-b}=d(d/d_*)^{(b-1)/2}.
\]
The optical scalar gives \(A_o=d\). Test the same discrete kick, drift and kick convention with this changed drift. The test is independent of the force during each kick. For \(b=3\) the extra assumption is a normal-independent mode of unit coordinate thickness with the same canonical calibration. A general holographic boundary operator has no such obligation.

Let \(L=G^TG+m^2I\). For each opening or closing take the least-squares position estimate \(\hat x=L^{-1}(G^T z_{\rm edge}+m z_{\rm pin})\). Each has error covariance \(C=L^{-1}/s\), independent across the two reads. At write j the rate \(y_j\) is read immediately before drift. Under the proposed coefficient A the vector
\[
 e_j=\hat x_{\rm close}-\hat x_{\rm open}-h A y_j
\]
is centred Gaussian with covariance
\(2C+sI/2+h^2 A^2/(2s)\), using A as a diagonal matrix. All unknown incoming motion cancels.

Starting on the second write, use the unit vector along \((A_2-A_o)y_{j-1}\) for all three tests, choosing the first axis on zero. Project \(e_j\) and divide by its predicted standard deviation. The direction is predictable and each standardized draw has the same standard normal law conditional on earlier reports and the entire independent load path. Weight these draws by the Euclidean norm of the diagonal of \(A_2-A_o\), skipping norms below \(10^{-12}\), and divide their sum by the root sum of squared weights. This is a standard normal under each specified hypothesis even at the load-selected stop. The different hypotheses and reduced panels use overlapping data. These diagnostics were devised after the first likelihood results.

| Histories | Increments | Optical | Hand, two spatial dimensions | Hand, three with fixed normal mode |
|---|---:|---:|---:|---:|
| First L1 | 70 | +0.09 | −0.62 | −1.33 |
| First L2 | 322 | +1.08 | −6.84 | −14.83 |
| Further L2 | 936 | +1.40 | −4.45 | −10.34 |
| Further L2 without longest | 690 | +0.93 | −4.52 | −10.01 |

The discrepancy persists without the longest booking. This excludes a specific account of the readings at the tested resolution. A different canonical gain, nonminimal kinetic weight, different choice of observer clock or a different holographic detector could change it. For example multiplying the hand scalar action density by \(\Omega^{1-b}\) restores the optical kinetic and gradient densities exactly. For mass squared μ² the remaining pin density has coefficient d Ω² μ² = d_* μ². Choosing μ² = m²/d_* restores the pin at fixed reference. Using a time-varying reference this way would require a varying mass normalization. This extra factor would be a local coupling. Invoking it alone would produce no new comparison to select that geometry.

## What a gravitational account would still have to explain

* The observed transfers depend on a fair difference, independent of the common meter signal. The [solitary contact test](motion.json) asks whether a signed difference tends to reach a slower hand. There is no such drift in this experiment. A collective probe needs an identity witness through ambiguous contacts.
* Only the opening supplies the exposure memory. Two histories from the same opening but with different later transfers use exactly the same exposure. A change in the reported direction of a later source therefore cannot alter these clock settings at fixed opening. The [heat kernel](HEAT.md) gives a spreading response to opening data. No inverse-distance law, equal-volume area change, universal acceleration or Einstein normalization follows.
* The two descriptions above share null cones. Neither determines an extra spatial coordinate. A de Sitter claim needs matched clocks, independent return times and a held-out bearing or trajectory, or a finite implication to those records on this same law. The [Arc depth construction](../unison/round_screen/BULK.md), [ordered channels](../unison/channels/LIMIT.md) and [overlap stationarity argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) have additional hypotheses. None is supplied by fitting d to the positions.
