# Three angles test whether the light paths have changed

**Two landing azimuths and one arrival bearing distinguish the predicted attraction from a rescaling of the same light geometry.** No flight time, distance unit or intensity enters the comparison. A change in where the two stationary rims are placed on the blank cannot fake the signal. The calculation predicts a signal on a supplied geometry. There are no matched v4 angle records yet.

[Forecasts](pencil_shape.json) · [Direct rays](pencil_shape.py) · [Interval test](test_pencil_shape.py) · [Independent tidal calculation](test_pencil_affine.py) · [Clock prediction](../row_26/middle_clock.md)

## 2a · One held comparison

Use Inner and Outer on the [compact pulse](../row_26/pulse_curve.md) and blank. Use the [two launch angles](../row_26/two_launch.md) at sines \(s_1=1/3,s_2=1/2\) from outward radial. Both rays go directly out through a stationary, spherically symmetric collar. Use the same two rims within each arm. Require calibrated local angles, common orientation, coverage of the two landing directions and no reflection, caustic or refraction. Compare only the two landing azimuths \(\Phi_1,\Phi_2\) measured from the emitter's central axis and the second arrival angle \(\beta_2\) from the receiving radial. Spherical optics gives \(k=\sin\beta_2/s_2=\sin\beta_1/s_1\) by conservation of angular momentum per energy. Reserve the first bearing to test that equality. Take \(0<k<1\).

Compute
\[
 B_i=\log\tan(\Phi_i/2)+
 \operatorname{atanh}\sqrt{\frac{1-s_i^2}{1-k^2s_i^2}},
 \qquad H=B_2-B_1 .
\]

* Every stationary spherical rescaling of the de Sitter blank predicts **H = 0**. This includes different stationary optical rim locations on the driven and reference arms. Time origins and overall clock rates drop out.
* For the [inverse-square exterior](../row_26/middle_clock.md) on radii \(1/4,1/2\), the prediction is **δH = .07041091067 T**, with \(T=E/(4\eta)\). The two widths give \(\eta\delta H=.24999687,.49999373\). Use an independent energy and coupling. If those same landing data were used to infer the response, the bearing alone is new.
* In a synthetic exact metric with mass parameter \(\mu=10^{-4}\), H lies between .00000704730 and .00000704732. Reversing the mass reverses the sign. With exact launches and independent errors of at most \(10^{-7}\) radians in each of the three observations per arm, interval arithmetic separates the driven minus blank prediction from the unchanged control. This is an instrument requirement for that example.

## Repeat just the second ray

Keep the same **areal** radii between arms for this additional check. Repeat the launch at sine 1/2 with the [tag spacing](pulse_window.md). Let Z be Outer’s arrival interval divided by Inner’s emission interval on their own calibrated clocks. Correct emission and reception delays. The same static metric requires \(k=(u/v)Z\). Use the measured bearing for H and the independent intervals for Z. The predicted responses satisfy
\[
 \delta\log Z=(C(u)-C(v))T=8T/5,\qquad
 \boxed{\delta H=.04400681917\ldots\,\delta\log Z>0},
 \qquad C(r)=1/[r(1-r^2)] .
\]
This checks time and bending together without fitting the strength. Two zero changes fail the positive prediction. A varying lapse with unchanged conformal optics can change Z and still gives \(H=0\). If the physical collar calibration in [both frames](../row_26/collar_area.md) holds as equality, it already fixes the radial form. These three sends then test its sign and shared interpretation. Otherwise retain the [two band means](../row_26/middle_clock.md) or another profile test.

## 2b · Why the comparison measures shape

Write \(\alpha\) for launch angle, \(\beta\) for incidence and \(\Phi(\alpha)\) for landing. The ratio of meridional to perpendicular lengths of a small beam initially circular in angle is
\[
 A=\frac{\sin\alpha\cos\beta\,\partial_\alpha\Phi}{\sin\Phi}.
\]
A change of launch plane by \(d\lambda\) gives input angle \(\sin\alpha\,d\lambda\) and output distance \(v\sin\Phi\,d\lambda\) on a rim of radius v. A change in α gives output \(v\,d\Phi\) along the rim. Projecting that separation onto the receiver's screen supplies \(\cos\beta\). Since k is constant on one fan of rays,
\[
 \frac{dB}{d\alpha}=\frac{A-1}{\sin\alpha\cos\beta}.
\]
Thus two launches integrate the distortion exactly. No numerical differentiation of the measured angles is needed.

For the tested static comparison \(F=N^2=1-r^2-2\mu/r\) up to a constant time unit, write \(x=1/r\), \(X=1/u,\ Y=1/v\), \(f=x^2-1-2\mu x^3\). On an outward ray with azimuth φ,
\[
 z=-dx/d\phi=\sqrt{f(X)/\sin^2\alpha-f(x)},\qquad
 \Phi=\int_Y^X dx/z .
\]
Differentiation in α gives \(\cos\beta\sin\alpha\,\partial_\alpha\Phi=J(\Phi)\) with
\[
 J(\phi)=z(0)z(\phi)\int_0^\phi d\lambda/z(\lambda)^2.
\]
As \(z'=x-3\mu x^2\), J solves \(J''+J=6\mu xJ\) with \(J(0)=0,J'(0)=1\). Therefore
\[
 A-1=\frac{6\mu}{\sin\Phi}\int_0^\Phi
   \sin(\Phi-\phi)x(\phi)J(\phi)\,d\phi .
\]
This has the sign of μ for \(0<\Phi<\pi\). At zero mass J equals the sine at **every** rim pair. A positive conformal factor preserves unparameterized null paths and local angles. It cannot change this zero even if the stationary rims move between arms. This is the [absence of image shear in conformally flat optics](https://link.springer.com/article/10.12942/lrr-2004-9).

On the blank \(x=[X\sin(\Phi-\phi)+Y\sin\phi]/\sin\Phi\). Inserting it gives
\[
 \left.\partial_\mu A\right|_0=2(X+Y)\tan^2(\Phi/2).
\]
It is .09529215 and .23611397 for the two launches. The independent test integrates the opposite trace-free tidal responses along the reference ray. The station shift and common magnification cancel.

## Why the free field alone cannot supply the change

On the fixed free scalar construction let \(W(f)=e^{i\Phi(f)}\) be a pilot and \(W(g)\) a later Weyl unitary. Read its real and imaginary parts on separate copies. The [canonical commutation relation](https://arxiv.org/pdf/1412.5945#page=13) gives
\[
 W(f)^\dagger W(g) W(f)=e^{i\Delta(f,g)} W(g),
 \qquad [\Phi(f),\Phi(g)]=i\Delta(f,g)\mathbf 1 .
\]
Divide the complex mean by the nonzero pilot-off mean on matched copies. This ratio is independent of the coherent displacement or thermal covariance at fixed smearing and dynamics. If the entire physical light cone is identified with the unchanged conformal scalar cone, that route predicts zero distortion even when the entropy changes. This is a restriction on the proposed identification. It allows an independent reconstruction from shared records with different propagation. A [finite phase response](probe_change.md) or [a change of emission](angular_ports.md) alone cannot supply the three angles.

A nonzero H would reject the conformal control under the stated calibrations. It would still require a separate test of the radial law, a calibrated source and a common geometry for clocks, light and free motion. The test is complementary to [the two clock ratios](lapse_survey.md).

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.pencil_shape` at repository root.
