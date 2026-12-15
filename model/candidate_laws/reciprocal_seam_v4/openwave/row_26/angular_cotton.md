# Can a local change of length unit make this reference round?

**No.** On the [three-dimensional angular pilot](angular_form.md) the reference has nonzero Cotton tensor at the centre. No smooth choice of a different length unit at each point and no change of coordinates gives a constant-curvature patch around it. This excludes one proposed identification with a totally geodesic de Sitter rest section. A different detector, a different slice or a different calibration of directions remains possible.

[Calculation](angular_cotton.py) · [Certificate](angular_cotton.json) · [Independent derivative check](test_angular_cotton.py) · [A deliberately round calibration](round_pilot.md)

## 2b · The check on shape

Use the same 15 signed comparisons of C and D at 12 and the same oblique coordinates, matrices \(q,A,M\), squared norm m, column w and metric g as in the [scalar derivation](angular_form.md). The image is a hypersurface of the unit four-sphere. Its second fundamental form in that sphere, up to orientation, is \(H=\alpha M\) with \(\alpha^2=4\det q/(m\det A)\). Put

\[
 t=(A^{-1}q_{0:4,4})_{1:4},\quad u=w/m,\quad b=u-2Mt .
\]

Projecting the second derivatives of the normalized launch on the tangents gives
\(\Gamma^l_{ij}=2M_{ij}t^l-u_i\delta^l_j-u_j\delta^l_i\).
The determinant formula gives \(d\log\alpha=-u-2Mt\), since the derivative of the first row of J is a tangent and each tangent derivative is \(2M_{ij}\) times the last row. Substitution gives
\(\nabla_k H_{ij}=\alpha(b_k M_{ij}+b_i M_{kj}+b_j M_{ki})\).

In a g-orthonormal frame diagonalizing M, let its eigenvalues be \(\lambda_i\). Insert the previous derivative into the Gauss expression
\(\mathrm{Ric}=2g+(\mathrm{tr}_g H)H-Hg^{-1}H\).
For the Schouten tensor \(P=\mathrm{Ric}-Rg/4\) and distinct k,i,j one gets
\[
 C_{kii}=\nabla_k P_{ii}-\nabla_i P_{ki}
     =2\alpha^2 b_k\lambda_k(\lambda_i-\lambda_j).
\]

At p=1/3 the discriminant of the cubic \(\det(m^2g-xM)\) is positive. The three components of b in the original oblique coordinates have signs −,+,+ by Cramer's rule. Both are exact checks over the rationals with √5. Thus b stays nonzero in the principal frame and the eigenvalues are distinct. At least one Cotton component is nonzero. The Cotton tensor of a constant-curvature metric vanishes and [its vanishing is conformally invariant in three dimensions](https://arxiv.org/abs/1509.05156).

The norm at p=1/6, 1/3, 1/2 is .102486, .133180, .179978 in the pilot's angular units. A separate numerical differentiation of g and P reproduces these values. A round control returns below \(4\times10^{-12}\). Only the zero test is independent of local units. This calculation concerns the calibrated simulated response, with no physical range assigned to its separation angle.
