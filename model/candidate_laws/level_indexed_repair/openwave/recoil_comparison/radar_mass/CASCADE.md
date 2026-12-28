# Three recoils can test the incident pulse's mass and weigh two targets

Ada prepares a reproducible incident pulse. She fires it once at a resting target A and once at a resting target B. In a third comparison she catches the pulse reflected from A and sends it straight into B without any intervening exchange. She weighs neither target in advance. On the elastic, collinear branch, the three target recoil speeds identify the ratio of the two target masses and the incident pulse's invariant mass in the same units. Reversing the order of A and B gives a fourth reading to predict. These are predictions about observers’ radar records. None of the three free recoils has yet been established on level-indexed repair. [Native radar comparison](native/README.md)

A related serial measurement tracks one pulse through A, B and A in succession. It removes the need to prepare matching copies of the incident pulse. [One pulse on a serial route](SERIAL.md) · [Four native visits to two stations](serial_tracks/README.md)

## The observer's three readings

For each target, use a **separate calibrated radar probe** to establish rest before the impact, and to time its free coast afterward. Its two distinct returns and two issues give the positive Doppler factor \\(D=\\sqrt{\\Delta r/\\Delta s}\\) in its own incident direction. The radar pilot's propagation and clock must be established independently of the science pulse. Reprepare A and B at rest between tests, or use independently identified instances. For a resolved repeatable pulse, denote the direct recoil at A by \\(d\\), the direct recoil at B by \\(x\\), and the recoil at B when it receives A's reflected pulse by \\(s\\). All three exceed one. The reflected incidence at B has the opposite direction in the common laboratory. [Local clock and mass-shell relation](RadarMass.lean)

Use \\(c=1\\). Write \\(U=E+p\\) and \\(V=E-p\\) for the incident energy and longitudinal momentum, with \\(U>V\\geq 0\\). Its nonnegative invariant is \\(\\mu^2=UV\\). This includes the massless case. Independent evidence must establish isolated collinear elastic scattering, unchanged target and projectile mass shells, actual return of the projectile after the first impact, negligible losses, and matched preparations across the three settings. Establishing a single particle additionally requires an independent multiplicity measurement. A multiparticle signal can have a nonzero total invariant even if each component is individually massless.

For a resting target of mass \\(M\\), conservation of the two light-cone components leaves outgoing projectile components \\(M+U-MD\\) and \\(M+V-M/D\\). Setting their product to \\(UV\\) gives, for the observed nonzero recoil,
\\[
 D=\\frac{M+U}{M+V}.
\\]
After reversal at A the two components in B's incoming orientation are \\(U/d\\) and \\(dV\\). A returning projectile has \\(U/d>dV\\); a projectile with the same mass as an initially resting target would stop on this branch. [Elastic branch and equal-target proof](Cascade.lean)

## Predict an unmeasured recoil, or reconstruct the masses

If the science pulse is massless, the two direct readings alone predict \\(s_0=1+(x-1)/d\\). The difference from this prediction is signed even when the two target masses differ. Put \\(k=V/(M_B+V)\\). The two B readings obey
\\[
  s_0-s=(d-1)(s+1/d)k.
\\]
A resolved positive deficit implies a positive pulse invariant under the stated premises. Exact equality forces \\(V=0\\); a measured interval straddling equality gives an upper bound. A resolved excess above \\(s_0\\) rejects at least one premise. If the target masses were independently established equal, the direct readings agree and the simpler prediction is \\(s_0=2-1/d\\). [Crossed-target identity](Crossed.lean) · [Equal-target resolution and controls](cascade.py)

With equal independently certified target masses one can keep an unknown spectrum. Pair the two recoils from **each incident shot** and compute its own residual \(2-1/d_i-s_i\) first. Every such residual is nonnegative, so an exactly zero weighted average forces equality on every shot with positive weight in the enrolled population. Averaging the Doppler factors first generally fails. Two massless shots with factors (2, 3/2) and (4, 7/4) yield an apparent positive residual of 1/24 if the factors are averaged first. In the unequal-target experiment the direct B shots are distinct exposures, so their incident preparations must also be matched. [Mixture controls](cascade.py)

The same deficit determines \\(k\\), hence the longitudinal components, without an assumed mass scale:
\\[
 \\frac{V}{M_B}=\\frac{k}{1-k},\\qquad
 \\frac{U}{M_B}=\\frac{x-1+k}{1-k},\\qquad
 \\frac{M_A}{M_B}=\\frac{x-1-(d-1)k}{(d-1)(1-k)}.
\\]
Their product gives \\(\\mu^2/M_B^2\\), and half their sum gives \\(E/M_B\\). If A is independently identified as the electron, the permitted electron anchor converts these ratios into energy units. For the held fourth reading, now aim the pulse first at B and then at A. Its predicted Doppler factor is \\((M_A+U/x)/(M_A+xV)\\). The checker encloses the invariant and the target ratio under independent interval errors on the three Doppler factors. The input to this method is repeatable \\((U,V)\\), or a sufficiently narrow, independently resolved incident class. Equality of two beam means alone does not fix a nonlinear recoil or eliminate differential acceptance.

**A control that fools the two-recoil assay.** In units \\(M_A=1\\), take \\(U=1,V=1/16,M_B=13/17\\). This is a massive projectile with \\(\\mu=1/4\\). It produces \\(d=32/17\\) and \\(s=47/32=2-1/d\\), exactly the result a massless pulse would give on two equal targets. A direct shot at B gives \\(x=32/15\\). The three readings recover \\(M_A/M_B=17/13\\) and \\(\\mu/M_B=17/52\\), then predict \\(705/544\\) for the reversed order. This is an exact synthetic control. No such numbers have been inferred from the simulator. [108 exact reconstructions, uncertainty enclosures and held predictions](crossed.py)

On the Level 4 apparatus, one caller dated two round trips and an independent task distinguished two preparations with the same returns. On a fixed Level 202 link the observed stretch changed with the enrolled tickets. Neither set of readings is a measurement of the free target coasts entering these formulas. To calibrate a chamber accepting the return from A, the three recoil readings would predict its incident energy \((U/d+dV)/2\) independently of any energy stored in that chamber. Compare its response on that beam to its response on the primary beam, of energy \((U+V)/2\), with the same acceptance. The next physical check is to distinguish a target that carries the recoil from a relay or support that can pay the same answers. [Level 4 receipts and surplus test](native/README.md) · [Fixed-link calibration](fixed_caller.py) · [Independent two-angle test with a beam-energy measurement](../../../experiments/particle_identification/joint/pair_line/TWO_ANGLES.md)
