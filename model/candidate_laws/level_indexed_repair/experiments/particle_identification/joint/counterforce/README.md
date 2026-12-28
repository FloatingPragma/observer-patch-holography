# Which push cancels on a charged target?

An elastic photon scattered by an isolated electron and the same photon scattered by its charge-conjugate positron have the **same electromagnetic scattering amplitude** at matched kinematics and spin. Even a phase-sensitive detector need not see a sign reversal. At low energy the incident field accelerates the target proportionally to \(q/m\), and the radiated electric field is proportional to \(q\) times that acceleration. More generally charge conjugation reverses each external photon state. In pure electromagnetic one-photon-in, one-photon-out scattering the two factors multiply to \(+1\) under conjugation of the matter states, with consistent external phase conventions. A fixed charged reference, an asymmetric medium or another interaction requires its own accounting. [Thomson response](https://farside.ph.utexas.edu/teaching/jk1/Electromagnetism/node107.html) · [Charge conjugation of photon states](https://courses.washington.edu/partsym/14Spr/notes_14.pdf#page=141)

A sign-sensitive alternative compares a measured electric impulse with an independent mechanical impulse on the same class of targets. Observers need to measure the target’s energy, the forces they apply, and which orientations they can distinguish. Two directions suffice even when the initial motion, mass and distribution of charges are unknown. The [same-cell target](../target_sign/README.md) provides a concrete test of whether one available work meter could make this measurement.

### A charge measurement with a finite null test

Use one calibrated inertial description and \(c=1\). Select a trial charge \(q_*\). On a common enrollment, give each free target a mechanical momentum change \(-q_*I\,n\) and an electric field impulse \(I\,n\) per unit charge, with \(I\ne0\). Under the independently established one-current coupling the net change is \((q-q_*)I\,n\). Reverse both impulses on a second exposure and run a blank on a third. Measure the final energy of that same target. Denote the average of the two driven energies minus the blank energy by \(S_n\). Repeated preparations can be used with common class and momentum weights, detector efficiency and energy calibration. Prove or bound all other impulses, changes of internal mass, selection effects, radiation losses affecting recoil, and work from the guide. Measuring the mechanical kick requires a standard applicable to each enrolled target. A supplied value of \(q\) in the instrument would make the test circular.

For one class put \(E=\sqrt{m^2+|p|^2}>0\), \(v=p/E\), \(x=|(q-q_*)I|\), and \(t=v\cdot n\). The two measured energies \(E_\pm\) have squares \(E^2\pm2Etx+x^2\), allowing exchange of the arms. Subtract \((E\pm tx)^2\). The difference is \(x^2(1-t^2)\). Also \(E_\pm\ge E\pm tx\) and \(E_\pm+(E\pm tx)\le2(E+x)\). Multiplying the difference and sum, then adding the two bounds, gives
\[
 S_n\ \ge\ \frac{x^2(1-t^2)}{2(E+x)} .
\]
For unit directions \(n_1,n_2\) at a measured angle \(\theta\), the sum of the two squared projections of \(v\) is at most \(1+|\cos\theta|\). Indeed the sum of the two axis projectors has eigenvalues \(1\pm|n_1\cdot n_2|\) on their plane, and \(|v|\le1\). Consequently
\[
 S_{n_1}+S_{n_2}\ \ge\
 \frac{(1-|\cos\theta|)x^2}{2(E+x)} .
\]
The bound holds class by class before averaging. With nonparallel axes, exact zero establishes \(q=q_*\) for **every populated class** of the finite enrollment. A single axis can give zero for a massless ray given a smaller impulse along its direction of motion. Averaging *signed velocities* can also cancel opposite charges. [Finite inequalities](Curvature.lean) · [Energy–momentum convention](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

For a simultaneous upper bound \(\epsilon\) on the sum of contrasts, initial energy at most \(E_{\max}\), and \(c_0\ge|\cos\theta|\) with \(c_0<1\), the fraction with \(|q-q_*|\,|I|\ge x_0>0\) is at most \(2(E_{\max}+x_0)\epsilon/[(1-c_0)x_0^2]\). The function \(x^2/(E+x)\) increases with \(x\). Use a demonstrated lower bound on the residual impulse under calibration error. For orthogonal axes, \(E_{\max}=10x_0\) and \(\epsilon=0.0005x_0\), the bound is **1.1%**. This is a sensitivity example. Test \(q_*=0\) on candidate radiation with the mechanical drive off, and \(q_*=-e\) on proposed negative leptons against an independent signed standard. Electric neutrality alone permits many kinds of radiation. The three charged leptons also share the same electric charge.

### A single weak probe can select the electromagnetic direction

The [four-rate comparison](../RATES.md) uses two matter probes because a squared amplitude loses its sign. Here one independently identified left doublet member and its scalar-linked right singlet can suffice for a **real, reproducible neutral field** \(aW^3+bB\). In the minimal current, their signed responses are \(r+t(g_W a-g_Y b)\) and \(r\), with nonzero \(t=T_{3L}\). Search for the same mechanical counter-impulse \(J\) on both chiral selections. If both two-axis tests give zero at that setting and sample the same nonzero drive \(I\), then
\[
 J+I[r+t(g_Wa-g_Yb)]=J+Ir=0,\qquad g_Wa=g_Yb .
\]
Thus the field lies along the electromagnetic direction, before the target's mass or absolute charge is known. If a second, independent unit-strength reference also establishes \(Q_R=-1\) on the one-cell fermion roster, the scalar-linked lower member and right singlet have the negative charged-lepton assignment. [Matter weights and additional spin and mass readings](../weak_weights/LEPTON.md)

This route requires a calibrated *signed impulse* from this same neutral field on each chiral selection, with other forces and their chiral dependence controlled. Equal phase-insensitive intensities or two zero signals on a disconnected instrument cannot substitute. A complex coherent field requires both independently referenced quadratures or independent evidence restricting it to a common real mode. Coherent-field calibration transfers to a counted emission only with an established relation between the prepared quantum and that field mode.

### What the Level 202 target actually reports

At 32676884, retain the three tagged arrivals and the separate 85-station sign readings on each of the previously prepared increments \(0,+1,-1\). On each exposure the target pays once to neighbour F and once to W. One originally captured unit must still be present through these two issues. Supply identical budgets to both neighbours and selectively allow their full three-door turns. Exactly one of the two bonds then carries net inflow \(-1,0,+1\), with zero net transfer on the other. Every transfer is recorded at both ends. F and W are distinct physical contacts. Their reconstructed momentum directions and the impulses received by the tagged target have no independent calibration here. [Preparation](PLAN.md) · [Science, work and marker books](books.json.gz)

| Initial target increment | Grant-free tasks the target pays for net transfers −1, 0, +1, on either selected bond | Symmetric work contrast | Symmetric contrast on the third-task shutter |
| --- | --- | --- | --- |
| 0 | 1, 2, 3 | 0 | +½ |
| +1 | 2, 3, 4 | 0 | −½ |
| −1 | 3, 4, 5 | 0 | 0 |

W independently brackets the third task between two positive marker receipts from 32676882. Its occurrence is a binary observable with a dose-dependent contrast. The capacity meter resolves every one-unit change and still gives exact zero symmetric work in all rows. Applying the kinetic theorem to this readout would certify an arbitrary selected charge: its response to stock is affine. The threshold can even single out the negative preparation by a zero produced solely by saturation. These are controls for the required **physical energy and momentum calibration on the participating target**. The independently established signed work-current response at this site remains reproducible.

Run `python3 -IBS read.py` for the two-ended scoring and `python3 -IB acquire.py` to reacquire all 36 comparisons on physical collars five and nine. A conditional mass comparison with measured freely coasting targets is given in the [two-body encounter](../coast_masses/README.md).
