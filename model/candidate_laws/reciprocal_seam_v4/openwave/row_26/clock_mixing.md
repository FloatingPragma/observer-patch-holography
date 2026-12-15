# Can one common rate explain the modular change?

**Two ordered tests can reject a common change of modular speed for a single hidden-sign pulse. Four suffice for the signed beam.** This checks a rate on a fixed span of linear responses. One selected mode can still define its own clock.

## 2a · Ordered records

In the [paired guide experiment](../row_28/guide_current.md) holders on E and D read X and Y signs at four taps on fresh launches. A sweep costs two local writes including waits. Form the product of the two weighted complex responses. At lags 0 through 3 the recorded comparison gives
\[
 W=(1,-1/4-i/2,-1/8,-1/32).
\]
Use \(C_{ij}=W_{i-j}\) with \(W_{-k}=\bar W_k\). Its leading minors are \(1,11/16,13/32,3589/16384\). The real skew matrix \(\operatorname{Im}C\) has determinant \(1/16\) on four times and \(1/4\) on the first two. Thus the instrument has the required noncommuting reference. On a driven input remeasure the ordered pairs separately. Stationarity of the reference does not imply it for the drive.

## The rank test

Take any positive definite Hermitian ordered Gram C of fixed real tests. Give coefficient vectors the norm \(z^*Cz\). Conjugating coefficients sends its square to \(z^* C^T z\), so the positive modular matrix for this real span is \(\Delta=C^{-1}C^T\). It is similar to a positive definite Hermitian matrix. A common clock rescaling on the same tests would send \(\Delta^{is}\) to \(\Delta^{i\lambda s}\) for all small s.

For a real symmetric change H with \(C+H>0\), direct subtraction gives
\[
 (C+H)(\Delta_{\rm new}-\Delta)=H(I-\Delta).
\]
The derivative version has \(C\dot\Delta=\dot C(I-\Delta)\) for a real symmetric tangent. For \(\lambda\ne1\), \(\Delta^\lambda-\Delta\) has exactly the rank of \(I-\Delta\), namely the rank of \(\operatorname{Im}C\). The same holds for \(\dot\lambda\Delta\log\Delta\) when \(\dot\lambda\ne0\). Diagonalize and count eigenvalues different from one. Thus a smaller-rank H or tangent excludes any such nonzero common change. Overall positive Gram gain cancels.

* On fixed linear scalar tests the [compact fair-sign displacement](pulse_curve.md) adds one real outer product per unit drive. The softened two-sided path gives the same tangent. Rank at most one loses to any nonzero commutator.
* The [beam](null_beam.md) has three real outer products with signs \(+,+,-\), hence rank at most three. For the difference of two arm slopes the test excludes a nonzero **difference** of common rates. Four is the smallest dimension in which the skew rank can exceed three.

**Passing control.** Write \(S=\operatorname{Re}C\). The full change to \(C_* = C S^{-1} C/2>0\) preserves the imaginary part and gives \(\Delta_*=\Delta^2\). Indeed \(C=S(I+K)\) with \(K=iS^{-1}\operatorname{Im}C\), and \(C_*=S(I+K)^2/2\) with transpose \(S(I-K)^2/2\). The [test](test_clock_mixing.py) checks the guide signs, two synthetic low-rank changes and this exact matrix control.

## 2b · Scope

The scalar displacement laws are supplied field comparisons. The guide checks the blank rank only. A physical modular interpretation requires an invariant span with the corresponding modular action, identified tests on both arms and calibration to the observers' own intervals. A compression of a larger modular flow need not equal this matrix flow. Basis drift, mixing, nonlinear response, a fit to a single timing moment or a different clock can escape the test. It gives no change of a causal cone or proper area.
