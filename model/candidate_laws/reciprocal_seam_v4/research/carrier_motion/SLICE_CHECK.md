# Can the C and D angles measure a de Sitter slice?

**The two groups can agree on fifteen comparisons and rule out one assignment of proper lengths.** Consider the exact intrinsic angular lengths on the calibrated family near its centre, with any constant conversion to length. They cannot be the distances on *any* smooth spacelike slice of a constant-curvature Lorentzian spacetime of dimension 3+1. The test allows arbitrary bending of the slice and any vacuum radius. It uses the reference preparation alone.

This leaves the C and D signs available as a source measurement. It leaves open another distance measurement, a different reconstruction from the signs and a geometry with matter. The argument concerns an exact identification. It gives no tolerance for approximate de Sitter behaviour in a noisy survey.

[Exact calculation](slice_check.py) · [Certificate](slice_check.json) · [Independent checks](test_slice_check.py)

## 2a · Which measurements enter?

Use release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the contacts. The [nine addresses and pilot](../../openwave/row_26/spot_metric.json) and [colour responses](../../openwave/row_26/exchange_form.json) belong to simulated v4 follow-ups. The calculation uses exact means from the finite law.

On the [first return](../../openwave/row_26/exchange_form.md), C at 1549354378 and D at 1549354381 pool their signed colour means at cut 12. A,B,E,F,G,H,I can recover the sum independently by subtracting their means from the calibrated total. Match continuing records including waits, from the release at cut 1. No duration is assigned to those waits. Choose the G,H lottery with odd probability \(1/3\). Keep both polarizations, their phase reference and every trial. The [five pilot profiles](../../openwave/row_26/spot_counts.md) give fifteen real comparisons including the diagonal. Restore the input norms. These entries form the positive definite matrix \(B\) of the [angular comparison](../../openwave/row_26/angular_form.md).

Use the pilot's oblique coordinates with \(M_{ii}=1\), \(M_{ij}=-1/\sqrt5\) for \(i\ne j\). These coordinates label preparation settings. Write
\[
v=(1,x^T,x^TMx),\qquad m=v B v^T,\qquad Y=vU/\sqrt m,\qquad UU^T=B.
\]
The measured normalized overlaps give \(Y(x)\cdot Y(z)\). Their local lengths induce \(g=dY\cdot dY\). The test concerns this metric, with intrinsic distances along the family.

## 2b · A test that allows a tilted or curved slice

The image lies in the unit sphere in five real dimensions. Define
\[
D=\begin{pmatrix}0&0&-1/2\\0&M&0\\-1/2&0&0\end{pmatrix},
\quad Q=U^{-1}DU^{-T},\quad N=|YQ|,\quad a=d\log N .
\]
Since \(YQY^T=0\), \(YQ/N\) is a unit normal in the sphere. Choose the normal sign for which the second form is \(h(u,w)=uQw^T/N\) on tangent rows. It is positive definite since \(h=M/(mN)\) in the input chart. Differentiating the second form in an orthonormal frame parallel at the point gives
\[
\nabla_k h_{ij}=-a_k h_{ij}-a_i h_{jk}-a_j h_{ik}.
\]
Indeed the radial component of each frame derivative drops out by \(YQ u^T=0\). Its component along \(YQ/N\) has coefficient \(-h_{ik}\) for the derivative of the \(i\)-th vector. Contracting that unit normal with \(Q u^T/N\) gives \(a(u)\).

At the pilot centre the three principal curvatures \(d_i\) of \(h\) lie respectively in
\[
(.00086,.00087),\quad (.085,.086),\quad (.399,.400).
\]
Also \( .5956 < \partial_{x_1}\log N < .5958\). Thus they are positive and distinct, and \(a\ne0\). The finite check below obtains these facts without measuring derivatives.

Suppose the same metric embeds locally as a spacelike hypersurface of a Lorentzian space of constant sectional curvature \(K\). Allow any \(K\). If physical distances are multiplied by \(c>0\), use the ambient metric divided by \(c^2\), which replaces the physical curvature by \(c^2 K_{\rm phys}\). This covers every constant calibration.

In an oriented orthonormal frame identify the three coordinate two-planes with their normals. The spherical Gauss equation gives curvature operator \(I+\operatorname{adj}h\). For a timelike normal the [Gauss and Codazzi equations](https://www.mdpi.com/2075-1680/14/3/155) require a symmetric second form \(b\) with
\[
C=\operatorname{adj} b=\beta I-\operatorname{adj} h,\quad
\beta=K-1,\qquad \nabla_k b_{ii}=\nabla_i b_{ik}.
\]
Here adj denotes the adjugate. Diagonalize \(h\) at the point. For distinct indices \(i,j,k\) put \(p_i=d_jd_k\), \(C_i=\beta-p_i\). The \(C_i\) are distinct. A three by three adjugate has rank zero, one or three. Thus \(C\) is invertible and \(b=\pm\sqrt{\det C}\,C^{-1}\) in a neighbourhood.

Differentiate in the frame parallel at the point, without summing the displayed indices. The identity for \(\nabla h\) gives
\[
\nabla_k C_{ii}=4p_i a_k,\quad \nabla_k C_{kk}=2p_k a_k,\quad
\nabla_i C_{ik}=-p_k a_k .
\]
Differentiating \(b\) and cancelling the \(p_k/C_k\) terms yields
\[
0=\nabla_k b_{ii}-\nabla_i b_{ik}
=2b_{ii}a_k\left(\frac{p_j}{C_j}-\frac{p_i}{C_i}\right).
\]
Choose any principal direction with \(a_k\ne0\). Since the \(p_i\) are distinct, this forces \(\beta=0\). Then \(\det C=-(d_1d_2d_3)^2<0\), contradicting \(\det C=(\det b)^2\).

**What if the unit changes with position?** For a spatial metric of constant curvature even a smooth position-dependent scalar correction fails. The Schouten tensor \(P=\operatorname{Ric}-Rg/4\) has matrix \((1+\sum p_i)I/2-\operatorname{adj}h\) in an orthonormal frame. Its [Cotton tensor](https://arxiv.org/pdf/1203.4433#page=2) has component \(\nabla_k P_{ii}-\nabla_i P_{ik}=2(p_i-p_j)a_k\ne0\) for the same choice of indices. Any metric conformal to a flat, round or hyperbolic spatial patch has zero Cotton tensor. This second test concerns those spatial geometries. The arbitrary-slice result above assumes one constant conversion.

## Checking the finite inequalities

Take rows \(v,\partial_1 v,\partial_2 v,\partial_3 v,(0,0,0,0,1)\) as \(J\), and \(q=JBJ^T\). Let \(d\) be the determinant of its leading four rows and columns, \(w=q_{1:3,0}\) with indices 1 through 3, and \(Z=m q_{1:3,1:3}-ww^T\). Then
\[
g=Z/m^2,\qquad N^2=d/(4m\det q).
\]
The second identity follows from \(JDJ^T=D\) and the last diagonal cofactor of \(q\). Since \(\det J=1\), only \(d\) and \(m\) vary in the formula for \(N^2\). The derivative of \(d\) uses three row replacements and their identical column contributions. This gives the reported interval for \(a\) at \(x=5(4,2,-1)^T/(21-4/\sqrt5)\).

The squared principal curvatures are the roots in \(t^2\) of
\[
\det\!\left(4m^3\det(q) M-t^2 d\, ZM^{-1} Z\right)=0.
\]
This follows by squaring the positive generalized eigenvalues of \(h\) relative to \(g\). The signs at the three interval endpoints are \(+,-\), then \(-,+\), then \(+,-\). The script uses rational arithmetic with \(\sqrt5\) for all decisions. It also checks the pilot registration against the deposited inputs.

**Controls.** A separate calculation differentiates the normalized map in orthonormal coordinates. It checks Codazzi by finite differences at \(K=1.1\) and \(2.4\), and independently checks the Cotton component. A different comparison with \(B=\operatorname{diag}(1,2M,1)\) gives a round sphere of radius \(1/\sqrt2\) and passes both checks. The test therefore distinguishes two distance assignments on the same family of settings.

## A different length prediction from the same signs

The quadratic identity \(vDv^T=0\) also supplies a different bilinear form. For each source setting \(p\), restore the **absolute** means to obtain \(B_p\), take any factor \(U_p U_p^T=B_p\) and set \(Q_p=U_p^{-1} D U_p^{-T}\). Write \(p_0=1/3\) and \(m_p=vB_pv^T\). Then
\[
dY_p Q_p\,dY_p^T=\frac{dx^T M dx}{m_p}.
\]
Indeed the terms from differentiating the normalization vanish since \(vDv^T=dvDv^T=0\). This contraction is independent of the factor chosen. A receiver can calculate it from the signed means and the **supplied** quadratic launch family. Normalized angles alone lose the scale of \(B_p\). There is no direct detector for \(Q_p\).

**A testable choice.** Multiply this form by \(m_{p_0}(x)\) once and hold the function fixed. That declares a flat reference metric \(M\) in pilot lengths. The candidate squared length is
\[
d\ell_p^2=(m_{p_0}/m_p)\,dx^T M dx .
\]
This changes the bilinear form on the observed profiles. The obstruction above applies to the original angular form. The flat reference is compatible with spatially flat slices of de Sitter, Minkowski and many expanding geometries. It selects no expansion rate.

The [integer contrasts](../../openwave/row_26/exchange_form.json) give \(m_p\) affine in \(p\). Estimate the fractional slope \(f=3(m_{1/2}-m_{1/6})/m_{p_0}\). Its predicted effects at the centre are
\[
.07825<\left.\partial_p\log d\ell\right|_{p_0}=-f/2<.07826,\qquad
18.1615<\left.\partial_p R\right|_{p_0}=2\Delta_M f<18.1616 .
\]
For the second identity differentiate the metric at the flat reference. The variation is \(-fM\), so the double divergence minus the Laplacian of its trace gives \(2\Delta_M f\). The [exact bounds](slice_check.json) follow by the quotient rule. If this metric measures proper length, the [small-ball identity](../../openwave/row_26/angular_form.md) predicts a negative area slope at fixed volume \(4\pi r^3/3\), with leading term \(-(2\pi/15)r^4\partial_p R\).

**Reserve the length measurement.** Freeze the launch settings, the reference conversion and the clock. Change only the G,H correlation. An independent range comparison near the centre should give the same fractional slope in all three directions. An unchanged length gives zero. No such length enters the estimate. A response of a physical area, the stress on that region and its coupling remain open.

**Detector control.** Multiplying every CD response by a source-dependent gain adds the logarithmic gain slope to \(f\). A spatially constant gain can fake the length change but cancels from \(2\Delta_M f\). A setting-dependent gain with logarithmic slope \(c|x-x_0|_M^2/12\) adds exactly \(c\) to the scalar slope while keeping the central length unchanged. Check the absolute CD means against the seven other holders on the same preparations and retain the all-holder normalization. A shared calibration error needs a separate standard. The [tests](test_slice_check.py) check both gain controls.

**For the gravity comparison.** Keep the source and the boundary survey distinct. An independent calibration of the spatial lengths on the same preparation can test this proposed dictionary. A positive change of angular scalar curvature alone does not supply the proper-area term in the [fixed-volume argument](../../openwave/row_26/short_proof.md). This test leaves the source detection and its signed transfer intact.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.slice_check" | cmp - "$d/slice_check.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_slice_check.py"
~~~
