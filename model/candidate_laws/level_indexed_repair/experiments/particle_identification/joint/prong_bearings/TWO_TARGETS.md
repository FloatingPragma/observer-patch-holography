# One beam and two targets can determine whether the projectile is massless

The [two-target inverse](INVERSE.md) also determines a massive projectile's rest energy as a fraction of its beam energy on these premises. The [remote catcher comparison](catchers/incidence/BEARINGS.md) tests whether its measured paths can supply the needed free bearings.

The common angular scale can be inferred along with the projectile mass. This removes one calibration premise from the [two-prong test](README.md). There must still be one inertial frame, a common beam energy and mass, a rest preparation for each target, isolated elastic scattering and the same detector geometry throughout. No global clock, absolute energy standard or previously identified target species enters the comparison.

Measure four distinct unordered angular pairs on each target. Suppose the instrument reads both transverse slopes in each scattering plane with a common unknown multiplier \(\lambda>0\). Their ratio gives the longitudinal share \(t\) exactly, while the observed squared transverse component is multiplied by \(c=\lambda^2\). Here \(c\) denotes this dimensionless scale only. The four-pair proof recovers the raw coefficients \(h_i=cH_i,\ f_i=cF_i\) without knowing \(c\). Define the measured combination \(w_i=(f_i-h_i)/h_i^2\). Then
\[
 h_i=\frac{2cM_i}{E+M_i},\qquad
 4c\,w_i=\frac{\mu^2}{M_i^2}-1 .
\]

**The decisive reading is unequal \(h\) and equal \(w\).** On the same incident beam, unequal \(h\) proves that the two targets have different rest masses. Equal \(w\) then forces \(\mu=0\). The beam fixes the missing scale through \(c=-1/(4w)\), and each target's mass in incident-energy units is \(M_i/E=h_i/(2c-h_i)\). A third prepared target can now be tested with the scale and \(w\) fixed in advance. Distinct positive masses and an independently calibrated charged-lepton sector would permit a lepton mass comparison. A field and number identification is needed to assign the massless projectile to the photon. Completeness of preparation determines what the resolved mass values say about the spectrum. [Checked implication](TwoTargets.lean)

**Resolution.** Order the measured \(h_1<h_2\), and let \(\Delta=1/h_1-1/h_2>0\). From \(2c/h_i-1=E/M_i\),
\[
w_1-w_2=(\mu/E)^2\Delta[c(1/h_1+1/h_2)-1]
  \ \ge\ (\mu/E)^2\,h_2\Delta^2/2 .
\]
The bound follows from \(c>h_2/2\). Resolved target separation and a finite upper limit on the contrast therefore bound the incident mass relative to its energy even without a known \(\lambda\). Propagate the full bearing intervals through all prong assignments. Use a positive lower bound on \(h_2\Delta^2\); an unresolved target difference cannot set this limit. A significantly negative contrast challenges the joint premises.

**An exact control.** Synthetic free collisions with \(E=3,\ M_1=1,\ M_2=3,\ \mu=0,\ c=5/4\) produce raw pairs \((h,f)=(5/8,35/64),(5/4,15/16)\). Read alone at unit scale, each permits \(\mu^2/M_i^2=1/5\). Read together they give \(w_1=w_2=-1/5\); the inferred scale is \(5/4\) and the recovered target mass ratio is \(3\). A massive beam with \(\mu=1,\ E=2,\ M_i=2,3\) counterfeits the massless test if the two transverse scales change to \(3/4,8/9\). Independent transfers of the same angular standard between both target settings are essential. [Exact panels and changing-scale control](two_targets.py)

**Three targets also weigh a massive beam.** As a function of \(z_i=1/h_i\), the three measured values must lie on \(w=A z^2+Bz+C\), with \(A=c\rho,\ B=-\rho,\ C=(\rho-1)/(4c)\), where \(\rho=\mu^2/E^2\). Three distinct targets determine the coefficients. For \(\rho>0\), read \(\rho=-B,\ c=A/\rho\) and check \(4AC=B(B+1)\); the constant negative curve is the massless case. Each value \(h_i/(2c-h_i)\) then gives a target mass in the same incident-energy units. This could weigh three selected charged-lepton branches on one prepared beam before identifying it as light. Additional identical-mass species would require a different test.

At 32676884 the one- and two-original target preparations were independently resolved by both the work meter and the common incident probe. Across the three returning prongs **no choice of fixed reciprocal directions**, even with a common unknown transverse scale, closes momentum balance for the two-original cohort. Those observations do not yield the two fitted curves. Replacing the prongs with remotely surveyed free tracks on a common aperture is the missing measurement. [Observer records and chart-independent exclusion](README.md#what-32676884-and-its-three-neighbours-measured)
