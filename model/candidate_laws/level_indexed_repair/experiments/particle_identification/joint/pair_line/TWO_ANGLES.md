# Weigh both participants without assuming the incident ray is massless

Suppose a free target is initially at rest. Measure the fraction of the incident projectile's **total** energy remaining in the scattered projectile at a right angle (\(u\)) and directly backward (\(v\)). If the fractions are **one half and one third**, the projectile has zero invariant mass and the target rest energy equals the incident energy. Either a single reproducible input or suitably matched ensembles can establish this reading. This identifies a mass shell. A counted electromagnetic excitation with transverse polarization and a lepton target of specified charge and spin still need independently calibrated measurements.

### Inverting the two measurements

Use \(c=1\). Let \(E>0\) be the incident energy, \(a=M/E>0\) the target rest energy in these units, and \(z=\mu^2/E^2\) for a projectile of unknown invariant mass \(\mu\). Enroll isolated elastic two-body events on the same free target class. Each participant keeps its own mass. Include the work and momentum exchanged with any supports when testing isolation. Calibrate the incident and outgoing directions, their angular acceptance, the total-energy zero, resolution and detector losses. Use total energy for a possibly massive projectile, including any rest energy left at the detector. Frequency ratios serve only after establishing the energy–frequency conversion over the lines used.

For a measured energy fraction \(r\) and scattering angle \(\theta\), energy and momentum conservation give
\[
 (1+a)r=a+z+\cos\theta\,\sqrt{(1-z)(r^2-z)}.
\]
Indeed the outgoing momentum magnitude in incident-energy units is \(\sqrt{r^2-z}\). Squaring the target's final four-momentum and equating its invariant to \(M^2\) gives the displayed equation. The positive-energy branch, \(0<v<u<1\), and a nonzero measured backward momentum give \((1+a)(u-v)=\sqrt{(1-z)(v^2-z)}\). [Energy and momentum conventions](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

Write \(t=(u-v)/(1-u)\). The right-angle equation gives \(1+a=(1-z)/(1-u)\). Substitution in the backward equation then gives
\[
 z=\frac{v^2-t^2}{1-t^2},\qquad a=\frac{u-z}{1-u}.
\]
A physical reading requires \(0<t\le v<1\). The familiar doubling of the reciprocal-energy shift, \(1/v-1=2(1/u-1)\), is *equivalent* to \(z=0\) on this domain. At \(u=1/2,\ v=1/3\), it also gives \(a=1\). If \(u=1/2\) alone is measured, a massive alternative has \(\mu/E=1/4,\ M/E=7/8\) and predicts \(v=4/11\). The second reading distinguishes it. [Checked inverse](TwoAngles.lean) · [Exact numerical comparisons](two_angles.py)

### A common mixture also has a sharp null test

For each kinematic class that can scatter at both angles put \(f(u)=u/(2-u)\). Factoring the inverse gives
\[
 v-f(u)=z\,\frac{1-2u+v}{u(2-u)}\ \ge\ 0.
\]
The numerator \(1-2u+v\) is positive from \(t\le v<1\). The function \(f\) is strictly convex. If the two arms sample the **same distribution of kinematic classes**, their means obey \(\bar v\ge f(\bar u)\). Equality forces every class of positive weight to have \(z=0\) and the same \(u\). Consequently even an unresolved common mixture with the exact means \(1/2,1/3\) consists entirely of massless projectiles on targets satisfying \(M=E\) for each class. The individual ratios must use their own incident energies, or one common calibrated narrow line. [Finite-mixture proof](TwoAngleMixture.lean)

A quantitative version applies if every admitted \(u\le U<1\). Replacing \(v\) by \(f(u)\) in the numerator gives \(v-f(u)\ge c(U)z\) with \(c(U)=2(1-U)^2/[U(2-U)^2]\). Also \(f(u)-f(b)-f'(b)(u-b)=2(u-b)^2/[(2-u)(2-b)^2]\ge(u-b)^2/4\). Average at \(b=\bar u\) to obtain
\[
 c(U)\,\overline{\mu^2/E^2}+\tfrac14\,\mathrm{Var}(u)\ \le\ \bar v-f(\bar u).
\]
Use a simultaneous upper bound on the right, including uncertainty in angle, calibration and weights. A small excess bounds even a minority massive component at a specified \(\mu/E\). Unequal acceptance can defeat the test. At \(a=3/4\), selecting \(z=1/8\) at 90° and \(z=3/52\) at 180° gives the exact apparent readings \(1/2,1/3\), though both samples are massive. Equal source drives do not establish common sampling among accepted scatters. [Matched pulse and acceptance control](../../../../openwave/recoil_comparison/README.md)

### What finite angular accuracy buys

For a single reproducible input define \(p(x)=\sqrt{(x^2-z)/(1-z)}\le x\). If the two measured cosines are \(c_u,c_v\), the exact relation is \(t=-c_vp(v)+(1+t)c_up(u)\). Thus \(|t-p(v)|\le |1+c_v|v+(1+t)|c_u|u\). This brackets \(p(v)\) using the measured intervals alone and the same inverse gives \(z=(v^2-p(v)^2)/(1-p(v)^2)\). For energy fractions within 0.001 of 1/2 and 1/3, with both cosine errors at most 0.001 about their respective settings, the conservative bounds are **\(\mu/E<0.071\)** and **\(0.9851<M/E<1.0051\)**. These are illustrative instrument requirements. Run `python3 -IBS two_angles.py` for outward bounds and the selection control.

On the [Level 202 recoil preparation](../recoil_direction/README.md), the same occupied gate sends work back along the incident contact in eight unmarked cases. J could immediately pay one task both before departure and after return. [Three-door work measurement](../recoil_direction/same_meter/README.md) A reflected projectile of nonzero momentum cannot keep the same total energy in an isolated elastic collision on a finite resting target. Equality of its energy would leave the target's energy and hence its momentum unchanged. The projectile could then only go forward. Treating a gate as a guide that absorbs momentum, or allowing energy below the work meter's resolution, gives different physical premises. The two calibrated energy fractions have yet to be measured on a Level 202 radiation candidate. The [annihilation-line comparison](KINEMATICS.md) explains how to connect the measured incident energy to the same charged species.
