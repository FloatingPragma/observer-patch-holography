# A boundary response from two groups of colour readings

**At the reference setting on the calibrated three-dimensional family, the whole boundary of a small ball shrinks at fixed angular volume as the GH odd rate rises.** The sign survives every fixed linear launch mixing that passes the calibration below. A separate clock or distance comparison must still establish whether this is the geometry of a physical region.

[Exact calculation](angular_form.py) · [Results](angular_form.json) · [Checks](test_angular_form.py) · [Ten short lengths](angular_ranges.md) · [One-setting measurement](angular_meter.md)

## 2a · What the receivers use

At the [first return](exchange_form.md) on matched Level 202 follow-ups, C and D add their polarization means at 12. The seven remaining holders reconstruct the same answer by conservation. Write K(p) for this CD form. The settings come from the [earlier two-cut pilot](spot_counts.md) with its chart and phase convention kept fixed. The five rows of its complex launch matrix L supply five profiles. For \(v=(1,x_1,x_2,x_3,|x|^2)\), command \(a=vL\) and normalize before sending. The coordinates x label preparations. There is no assigned distance between their outputs.

Compare every unordered pair of profiles including the five self comparisons, 15 real means in all. Restore the actual input norms after any mixing to get \(B=\mathrm{Re}(\bar L K L^T)\). Then the normalized signed overlap for any two commands is

\[
 c(x,y)=\frac{v(x)Bv(y)^T}{\sqrt{m(x)m(y)}},\quad m(x)=v(x)Bv(x)^T .
\]

The [test](test_angular_form.py) predicts two new pairs by this formula and propagates both directly. The phase convention is part of the instrument. Using the absolute value of a complex overlap would ask a different question.

| Initial GH odd p | Original scalar | Reflected scalar | Matched GH odd s at 4 |
|---:|---:|---:|---:|
| 1/6 | 6.05786343 | 6.08408137 | 1/4 |
| 1/3 | 6.06935083 | 6.06935083 | 1/3 |
| 1/2 | 6.08613563 | 6.05494683 | 5/12 |

**The control agrees on every reference angle.** For \(K_*=K(1/3)\) and z the difference of F and D, replace each input column by its reflection \(T=I-2zz^\dagger K_* /(z^\dagger K_* z)\) before normalization. This choice came from checking simple signed contrasts. Since \(T^\dagger K_* T=K_*\), all normalized reference overlaps agree. The slopes in p are +.08200840 and −.08764411 at the centre. The reference centre's absolute CD sign separates these two preparations, .16078632 versus .04172264. An absolute error below .059 on this reading suffices to distinguish the two ideal predictions.

## Where the scalar comes from

For either preparation B is positive definite throughout the interval. The code checks its leading minors at p=1/2. The [transfer inequality](ColourTransfer.lean) orders all earlier forms above this endpoint. Thus \(Y=v B^{1/2}/\sqrt m\) is a unit-vector realization of c. Its derivative has rank three everywhere because v starts with 1 and its next three coordinates are x. Use intrinsic lengths on this image. The calculation does not replace those lengths by straight chords or ambient arcs.

In orthonormal input coordinates let J have rows v, its three derivatives and the last coordinate vector. Set \(q=JBJ^T\), \(A=q_{0:4,0:4}\) with the first four rows and columns. Write \(w_i=q_{i0}\), \(Q_{ij}=q_{ij}\) for i,j from 1 to 3. Then

\[
 g=Q/m-ww^T/m^2,\qquad
 \sigma=\det q/\det A,\qquad
 R=6+\frac{4\sigma}{m}\{(\operatorname{tr}g^{-1})^2-\operatorname{tr}(g^{-2})\}.
\]

Indeed the last row after projecting away the first four has squared norm σ. Normalizing the input produces the radial second fundamental form of the unit sphere. The only other normal term comes from the final component of v with Hessian \(2I\), giving \(2\sqrt{\sigma/m}\,I\). Contracting the Gauss equation gives the formula. The constant 6 comes from the normalization. It supplies no evidence for a de Sitter vacuum.

**Interval proof.** In the pilot's oblique input coordinates use the positive reference metric M from [the registered directions](spot_metric.py) and replace the last component by \(x^TMx\). Put

\[
 d=\det A,\quad Z=\operatorname{tr}[M^{-1}(mQ-ww^T)],\quad
 N=8\det(M)\det(q)m Z,\qquad R=6+N/d^2 .
\]

This follows by transforming g back to orthonormal coordinates and using the three-dimensional trace identity. Every entry is now over the rationals with √5. At the pre-existing centre the Bernstein coefficients of \(N'd-2Nd'\) on [1/6,1/2] are all positive for the original pilot, all negative for the reflection. Since d is positive and the Bernstein weights are nonnegative and sum to one, both signs hold throughout. The [ten-length reconstruction](angular_ranges.md) checks the limit numerically. A single larger radius can give the opposite ordering.

## Which calibrations force the sign?

Allow a fixed unknown complex linear mixing T before unit normalization, common to the two polarization arms. Require every launch used to have a nonzero output. Calibrate absolute CD means on the same trial denominator as the total over all holders. Use both quadratures for cross comparisons.

1. Test all five normalized ABCDF basis launches at the reference. Their total Gram matrix must be I and their CD Gram matrix \(K_*\). Then \(T=U\,\mathrm{diag}(t_i)\) with \(t_i>0\), U unitary and \(U^\dagger K_* U=K_*\). A fourfold gain at F passes every one of these tests but gives slope −.04438506.
2. Add the normalized sum of the five commands. Its five total overlaps must all be \(1/\sqrt5\). They are \(t_i/\|t\|\), forcing one common gain. The fourfold control gives squared overlaps .05,.05,.05,.05,.80. It fails this test.
3. Equivalently use the modes of \(K_*\). Check the three distinct positive CD eigenvalues and the two zero means on the five normalized eigenmode commands. Check pairwise orthogonality of the three active outputs using total overlaps. Attaining the largest Rayleigh value fixes the top ray. Repeating on the orthogonal complement fixes the others. Positivity puts the remaining two in the kernel. Two squared overlaps of the normalized sum of the **three active commands** with the active outputs, both 1/3, force equal active gains. This suffices for angles and active probes. Dark admixtures can still affect absolute means. If the post-mixing norms are unknown, compare each pair directly by dividing by its measured CD self norms. The 15-entry inversion needs the post-mixing norms.

Write D for the Hermitian derivative of R with respect to K and H for \(K'\). Let P project onto the active space. Within it split PDP and H into their diagonal and off-diagonal parts in the eigenbasis of \(K_*\). Any remaining U acts there by phases. The diagonal contribution to \(\operatorname{tr}(D U^\dagger H U)\) is fixed at about .08636810. By Cauchy–Schwarz the change from the off-diagonal terms is at most the product of their Frobenius norms, about .02768918. The exact result is

\[
 \boxed{.058<\partial_p R|_{1/3}<.115}.
\]

The [certificate](angular_sign.py) differentiates the determinant formula, verifies three distinct positive modes by the Gram determinant of \(P,K_*,K_*^2\) and projects onto their span to obtain the diagonal part exactly. It compares the squared bound in rational arithmetic with √5. [An independent six-coordinate calculation](test_angular_sign.py) checks the derivative in all nine Hermitian directions of the active space. [Numerical values](angular_sign.json)

## 2b · Implication and limit

In this angular geometry the [small-ball expansion](spot_metric.md) at fixed volume \(4\pi r^3/3\) gives
\(\partial_p A=-(2\pi/15)r^4\partial_p R+O(r^6)\).
The leading sign is now forced on the calibrated family. This conclusion is local in the input chart. It assumes exact calibration, no change in the mixing during the source sweep and a smooth family of responses. These are simulated follow-ups with a chosen receiver group and pilot. Independent physical ranges, the regional stress and the unfitted strength are still needed for [the gravity argument](short_proof.md).
