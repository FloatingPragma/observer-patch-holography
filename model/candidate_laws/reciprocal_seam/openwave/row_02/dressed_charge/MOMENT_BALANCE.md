# Weighing a beam with a spread of momenta

Observers can infer a common rest energy from energy histograms after opposite mechanical impulses, even when none of the incoming particles is at rest. The inference needs a free branch and independently justified momentum transfers. **The three receivers on the Level 202 guide reject that interpretation of their phase pulses.** The first two pulse sizes would give a populated line negative total energy. The third misses a separate prediction on both guide settings.

[Exact inverse and detector reader](moment_balance.py) · [Independent checks](test_moment_balance.py) · [Guide preparation](../catalogue_balance/IMPULSE.md)

## What the observers compare

Prepare matched copies of one tagged excitation. In one surveyed inertial frame measure its energy on the incident beam and on separate copies after each sign of one, two and three equal impulses along each surveyed axis. Keep the signs separate. For each setting record the full energy histogram in the same units with the same unknown additive zero. The initial momentum distribution can have drift and correlations. The argument requires the same incident law and weights at every setting, including the treatment of failed preparations and unresolved outcomes.

Write the total energy as \(E=h+z\), where \(h\) is the spectrometer reading. In energy units let \(P_i=cp_i\) and let the momentum transfer along axis \(i\) be \(\pm n\sqrt{s_i}\), with \(s_i>0\) independent of the incident component. The signed impulses must be elastic and leave every other momentum component unchanged. Account for the support, the drive and all outgoing fields. A phase command, by itself, establishes none of these conditions.

On the [positive mass shell](../../../../../../Lean/Geometry/MassShellKinematics.lean) with rest energy \(R\), \(E^2=R^2+\sum_i P_i^2\). The [single recoil inverse](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) uses one kinetic gain from rest. For a beam, each component gives

\[
 E_{\pm n}^2=E^2+n^2s_i\pm2n\sqrt{s_i}P_i .
\]

Let \(\Delta_n f\) be the mean of the two outgoing means of \(f\) minus its incident mean. Put \(W_n=\Delta_n h\) and \(D_n=\Delta_n h^2\). Taking the sign average after squaring cancels the entire term in the unknown initial momentum. This fixes the zero on the first axis whenever the denominator is resolved.

\[
 D_n+2zW_n=n^2s_i,\qquad
 z=\frac{D_2-4D_1}{2(4W_1-W_2)},\qquad
 s_i=D_1+2zW_1 .
\]

The third size must give \(D_3+2zW_3=9s_i\). The signed difference between the two outgoing second moments must grow in proportion to \(n\). These tests apply even to a mixture of masses preserved by the impulse. Neither requires knowing the absolute size of the kick.

## Separating rest energy from transverse motion

Set \(A=\langle E^2\rangle\) on the incident beam and \(T_i=\Delta_1 E^4\) on each axis. Squaring the component identity again and averaging over signs gives

\[
 T_i=2s_i A+s_i^2+4s_i\langle P_i^2\rangle,\qquad
 R^2=A-\sum_i\frac{T_i-2s_i A-s_i^2}{4s_i}.
\]

The last equality requires a complete orthonormal basis and one common rest energy. With one axis the remainder includes the mean squared transverse momentum in energy units. With several masses the complete sum gives the mean square rest energy. For size \(n\) the fourth moment must change by \(n^2T_i+(n^4-n^2)s_i^2\). Size two on the first axis helps set the energy zero, so its fourth moment checks consistency on that panel. Size three contributes no input to the fit.

The exact detector control uses \(R=2\), \(z=1/2\), momenta in energy units \((-1,0,1)\) and \((1,2,0)\) with weights \(1/4\) and \(3/4\), and kick sizes \(1,2,3\) on the three axes. The inverse receives only the signed histograms. It recovers \(A=33/4\), \(\langle P_i^2\rangle=(1,3,1/4)\) and \(R=2\). The first axis alone gives \(29/4\) for the remainder. Splitting a line at the third size while keeping its second moment fails the fourth-moment check. These are planted exact probabilities. Applying the inverse to finite samples requires joint bounds on the histograms, bandwidth and unresolved tails through fourth order, with the denominator and each \(s_i\) separated from zero.

## Which Level 202 records enter the test?

Use the [signed probability panels](../catalogue_balance/impulse.json) for footprint 79044661257994, release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The panel SHA-256 with LF endings is `ac0fa117a072cc47a12879da088435fbb7a0c3e87e9385e0bf8fbde730d8feaa`. The archive identifies the negative lower at A, 1553752664, and its partner at 1553752688. Receivers B and C are 1553752667 and 1553752665. The coherent guide, exchange exposure, stationary preparation and phase pulses are supplied on replicas. The panels give calculated probabilities. The calculation below is a retrospective inference from those probabilities.

Start at A and average the eight waits of the [stationary preparation](../catalogue_balance/IMPULSE.md). This preserves every incoming energy weight. For each signed pulse read the occupancy probabilities \((p,q,r)\) and both odd exchange probabilities \((l,m)\). Put \(u=(p+q)/2-l\) and \(v=(q+r)/2-m\). These are the real nearest-neighbour coherences. In exchange units the guide generator \(H\) has diagonal \((a,b,c)=(1/2+g,5/4+2g,1+g)\) and nearest-neighbour entries \(-1/2\). Here \(c\) labels the last diagonal entry. The two load costs are \(g=0,8\).

Write \(x,y\) for \(u,v\) at zero pulse. The 02 entry of \([H,\rho]=0\) and \(c-a=1/2\) give \(\operatorname{Re}\rho_{02}=x-y\) on the stationary input. A phase of \(n\pi/6\) per step multiplies this outer coherence by a phase of twice that angle. Averaging over signs cancels its imaginary part. Direct multiplication by \(H\) and \(H^2\) gives the two moments, with the second expression understood under that sign average.

\[
 \begin{aligned}
 \langle h\rangle &= ap+bq+cr-u-v,\\
 \langle h^2\rangle &=a^2p+b^2q+c^2r+(p+2q+r)/4
 -(a+b)u-(b+c)v+(x-y)\cos(n\pi/3)/2 .
 \end{aligned}
\]

This reconstructs a second moment using the stated guide and stationarity. No independent energy histogram or mechanical impulse is present in the archive. The reader uses both signs for sizes 1, 2 and 3. It ignores the stored mean energy and current columns.

| Load cost | Inferred \(z\) | Upper bound on lowest occupied total energy | \(D_3+2zW_3-9s\) |
|---:|---:|---:|---:|
| 0 | −0.27858981 ± 0.00000077 | −0.028589 | −0.01180727 ± 0.00000014 |
| 8 | −9.78290028 ± 0.000294 | −1.28260 | −0.01021035 ± 0.0000102 |

The launch vector at A is cyclic because the first three columns obtained by applying \(I,H,H^2\) to it are triangular with nonzero diagonal. Every line therefore has positive incident weight. At zero load cost the uniform vector has Rayleigh quotient \(1/4\), bounding the lowest line from above. At cost eight the incident mean \(17/2\) supplies an upper bound. Even the most favourable inferred zero puts that line below zero in each case.

The error allowances propagate \(10^{-10}\) per printed occupancy or odd probability at exact guide settings. The changes \(W_n,D_n\) have absolute errors bounded by \(2\epsilon(a+b+c+4)\) and \(2\epsilon[a^2+b^2+c^2+3+2(a+2b+c)]\) respectively. The reader bounds the denominator away from zero before propagating the quotient and the residual. These allowances cover decimal precision only. An independent calculation with the exact stationary matrices gives \(x,y=(6,4)/31\) or \((70,4)/1183\) and a third residual of \((1-\sqrt3)(x-y)/4\).

The failure concerns the joint identification of these phase pulses as rigid mechanical impulses and the guide energies as free energies up to a common zero. A free recoil and the identity of the lightest charged lepton require their own observer evidence. No electron energy anchor enters the comparison.

Run from the repository root.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.moment_balance
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_moment_balance.py
~~~
