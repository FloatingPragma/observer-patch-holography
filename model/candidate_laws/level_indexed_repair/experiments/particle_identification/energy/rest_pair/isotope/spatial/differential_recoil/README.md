# Three packets recoil differently under the same measured impulse

**Ada and Bea distinguish three positive effective inertias on one fixed radial Hamiltonian.** First they enroll the red, higher and sixth-level packets by their earlier optical records. A separate phase meter checks the common grating impulse. The observers then measure the motion of each packet's centre on forward releases. The largest effective inertia ratio, **higher to sixth, is 1.000018659–1.000018837**. The same kinetic coefficient governs all three. [Original source and distinguishing measurements](../../../../../../../openwave/chamber/line_weights/pulsed/README.md) · [Paid recoil books](books.json.gz)

### 2a, 2b · The impulse and the motion

The three enrolled fields have mean radii of 10.60535, 21.15845 and 51.19342 chamber length units before the kick. Apply the same spatial phase grating to each. A separate equally populated two-bin standard gives signed cosine and sine counts of (7,361,695, 4,021,712) for the first positive kick and (4,532,384, 7,058,769) for the held double kick, at gain 8,388,607. They correspond to phase steps of 0.5 and 1 radian per bin. Flipping the grating reverses the sine reading. Independent phase readings on the s amplitudes at bins 160 and 161 confirm the same rotation on each actual packet. The grating calibrates a change of lattice quasimomentum in the chamber's action units.

| Enrolled packet | Velocity before impulse | Half the velocity difference between +8 and −8 kicks | Held half-difference at ±16 |
|---|---:|---:|---:|
| Red | −0.000000596 to +0.000000596 | 7.670428294–7.670429486 | 13.46286867–13.46286987 |
| Higher | −0.000000581 to +0.000000611 | 7.670403734–7.670404926 | 13.46282557–13.46282677 |
| Sixth | +0.000000168 to +0.000001360 | 7.670547540–7.670548732 | 13.46307797–13.46307917 |

The sixth packet already has a small resolved outward drift. The signed difference between the opposite-kick velocities cancels the initial-current term. Combining both impulse measurements gives higher/red **1.000003113–1.000003291**, red/sixth **1.000015457–1.000015635**, and the higher/sixth ratio above. On a copy of the higher packet, reversing the sign of every other bin retains every initial local population and reverses the signed recoil. The two observers decoded the same results on complete Level 4 and bounded Level 202. Each 16-word Level 202 motion exposure used 297,094 payments and completed by Ada's credit 32,797 and Bea's credit 66,234. [Acquisition](acquire.py)

### Why the velocity comparison weighs the packet response

Let \(h\) be the bin spacing, \(-K/2\) the neighbouring matrix element, and \(Z=\sum_{\ell,j}\overline{\psi_{\ell,j}}\psi_{\ell,j+1}\) on the enrolled field. The position commutator gives \(v(q)=Kh\,\mathrm{Im}(e^{iqh}Z)\) immediately after a kick \(q\). All diagonal terms cancel. Thus the measured odd velocity \(S(q)=[v(q)-v(-q)]/2=Kh\,\mathrm{Re}(Z)\sin(qh)\). The first impulse and the separately measured grating cosine predict the held value \(S(16)=2\cos(8h)S(8)\) on each packet. The inverse differential response at zero impulse is \(m_{\mathrm{eff}}=1/[Kh^2\mathrm{Re}(Z)]\), so at a common impulse the mass ratios are inverse odd-velocity ratios. The change in nearest-neighbour coherence explains the unequal responses. A bare constituent mass would have to survive a change in the packet's phase preparation. No native travelling repair unit has yet been coupled to this relative-coordinate grating. [Kinetic-coefficient measurement and constituent ambiguity](../CONSTITUENTS.md)

### Resolution

Six forward population comparisons give displacements on two overlapping grids with steps \(2^{-18}\) and \(2^{-19}\) in the supplied dwell units. A four-step forward derivative estimates the initial velocity on each grid; the two estimates differ by less than \(2\times10^{-8}\). Since the velocity operator has norm at most 16 and \(\|H\|\le1280\), the coarse-grid differentiation error is at most \(16(2\cdot1280)^4\Delta^4/5 < 3.0\times10^{-8}\). The reader also propagates half a \(2^{-48}\) displacement count and a conservative \(2.5\times10^{-13}\) numerical allowance per position change. The acquisition cross-checks the short-time series against a separate matrix-exponential propagation. These allowances are included in every displayed interval. [Independent reader](read.py)

Run `python3 -IBS read.py` to audit both grids, the controls and all ratios. Run `python -IB acquire.py` in the reference-law environment to reacquire the books.

Independent port populations and alternating-phase work predict all three velocity ratios at both kicks. The port calibration tests whether one kinetic coefficient explains the measured differences. [Two independent forecasts](calibration/README.md)
