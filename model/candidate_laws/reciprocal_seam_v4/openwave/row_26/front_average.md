# When does the last arrival predict the force?

**For the spherical response with two constant gains, one shell volume and one timing contrast suffice.** Agreement forces the same strength at every release radius. The signed field construction has an obstruction. Changing the directional waveforms while keeping their delay prescription cannot move a regular light front along its path. This holds even for a small correction to the leading field limit.

[Shorter test with two stations](crossed_tags.md) · [Finite implications in Lean](FrontAverage.lean) · [Calculation](front_average.py) · [Receipt](front_average.json) · [Tests](test_front_average.py) · [Finite test without a front](aperture_difference.md)

## 2b · When a shell measurement is already available

C and D weigh a [signed pulse](sky_clock.md) on fresh copies. Suppose Inner and Outer agree on the physical areal radii \(u=1/4,v=1/2\), and share a stationary empty exterior and the same clock and length calibration with the light relays. Use unit de Sitter radius, \(c=\hbar=1\), and a small drive t. The [two-gain hypothesis](sky_clock.md#2b--shortest-conditional-bridge-to-gravity-on-this-family) is

\[
 ds^2=m^{-2}[-(1-2t A/w)dm^2+(1+2t B/w)dX^2]+O(t^2),\qquad w=|X|/m .
\]

Here A and B are independent constants for a given source. The form of this response is an assumption. At fixed areal r the spatial mass slope is \(M=B+(A-B)r^2\). The inward release strength on the probe's proper clock is \(D(r)=-r^2\delta\ddot r=A+2(B-A)r^2\). Require [full rest at release](rest_launch.md) and geodesic motion on this same metric. Subtract the blank and take drive derivatives throughout.

1. Survey [proper shell volume](shell_readout.md) between the fixed rims. With \(q_r=\sqrt{1-r^2}\), the normalized slope is
   \[
   S=\frac{\delta V}{4\pi(1/q_v-1/q_u)}
     =\frac{\int_u^v r M(r)q_r^{-3}\,dr}{1/q_v-1/q_u}
     =kA+(1-k)B,\qquad k=1-q_uq_v=.16147451 .
   \]
   The weight follows by integrating \(r^2\,d(1/q_r)\). S here denotes a volume comparison.
2. At Middle, match [fifteen light contacts](../row_27/four_signals.md) and record the last proper arrival slope L at D of that relay arrangement. Use its blank size 1/32. All first-order movements of the eight common events cancel. Each fixed chord delay depends only on A+B since \(dm/d\ell=1+t(A+B)/w\) along a null segment of coordinate length \(d\ell\). The equal-unit calculation therefore gives
   \[
   P=L/(-.001001541256095)=(A+B)/2 .
   \]
   The denominator is a geometry prediction with the stated placement and receiver velocity. No driven datum calibrates it.

[The finite algebra](FrontAverage.lean) now gives
\[
 P=S\iff A=B,\qquad
 (1-2k)(D(r)-S)=2(1-k-2r^2)(P-S).
\]
Thus exact agreement gives \(M=D=S\) over the band. For \(|P-S|\le e\) the release error is at most \(2e/(1-2k)\) through Outer. Include timing, volume and calibration errors in e, and use a lower bound on \(1-2k\) if the rims are uncertain. Averaging two epochs tests only their common weighted mean. A zero P together with S=1 would imply A=−1.47699 and B=+1.47699, **outward** change inside Outer and zero at Outer.

**Strength without a fit.** If [two physical entropy balances](sky_volume.md) give \(S=E/(4\eta)\) with independently fixed positive [area coefficient](shell_scale.md), the one remaining test in this class is \(P=E/(4\eta)\). Then the extra proper acceleration is \(-E/(4\eta r^2)\) per unit drive. Using the [finite constant power bins](sky_tensor.md) at N=960, the predicted values of \(\eta L\) are −.00345837 wide, −.00640056 narrow, −.00324222 early and −.00367452 late. Use the same smoothing and calibration on both sides. The last two must have ratio 17/15. These are targets for a future comparison. The signs do not supply the survey, the relays or η.

## 2a · A restriction built into the directional measurements

Keep the emitter and its comparison fixed. Divide the receiver's [linear field reading](../row_28/current_field.md) by its known smooth gain m. For any set of directions ν the resulting signed comparison has the form
\[
 F(m,X)=\sum_\nu c_\nu J_\nu(m-\nu\cdot X),\quad |\nu|=1 .
\]
Each profile can include all correlations with the emitter, phase changes, scattering and interpolation of the clock bins. Coefficients can depend on the sender and the preparation. All receiver dependence in a term must enter through its one projected label. Use the full [signed comparison](../row_27/field_front.md) before interpreting it as an arrival. An earlier projected appointment reverses the intervention and the sign.

Average over a sphere of receiver offsets n about Y. Since \(\nu\cdot n\) is uniform on [−1,1],
\[
 2R\left\langle F(m,Y+Rn)\right\rangle_n=\int_{m-R}^{m+R}F(s,Y)\,ds .
\]
This holds separately for each term, even for one direction and discrete stop bins. Equivalently every profile satisfies \((\nabla_X^2-\partial_m^2)F=0\) distributionally because \(|\nu|=1\). These identities come from the receiver prescription. No field dynamics, independent directions or factorization of fourth moments were assumed. They survive differences, multiplication by any mesh-dependent scalar and distributional limits on a common open chart. For weak limits average with smooth test weights before passing to the limit.

**Pilot.** C takes the [two interventions](mark_tail.md) on the prepared E and D paths at holders 1542…1545. Two continuing records, including waits, make one sweep. Use m=1/8+n/N, N=160, the centred wide signed launch and all outcomes. Keep the sender at .45, use .55 at the receiver and one direction perpendicular to the reference radial segment. Use the nearest even sweep for projected offsets on the receiver sphere of radius 3/N. The sender stops at 52 and the three receiver stops are 66, 68 and 70. The gain removed is the receiver event label before projection. The three bins −2,0,+2 give the same weights from the clock and from solid angle. The response is \(4N^2(.45)\,\partial_t\operatorname{Im}W\) on one pair. The control moves the bin edges from equal cosine increments to equal polar angle increments and integrates with the correct solid angle.

| Probe | Sphere | Clock | Changed edges |
|---|---:|---:|---:|
| Colour 3 | −.454986 | −.454986 | −.445314 |
| Source colour 2 | −1.237798 | −1.237798 | −1.209423 |

These are simulated expectations for an assembled set of appointments. The equal averages check the construction. No physical sphere of receivers or achieved shot precision is assumed.

## 2b · Why a changed amplitude cannot make a light front move

Suppose this comparison has a [regular direct front](../row_27/field_front.md) in a common chart, at every sufficiently short separation. Set \(d=|X-X_0|>0,\ u=m-m_0-d\) about a fixed emitter. On the blank let the direct term be \(H(d,n)\delta(u)\) with H smooth and nonzero. A shift \(t\tau(d,n)\) contributes \(-H\tau\delta'(u)\) to the variation. Allow smooth amplitude changes and interior terms of distributional order zero in the variation. For the blank assume a smooth tail up to the front, possibly with a step. Exclude a second singular response cancelling the shift.

In these coordinates the flat operator above is
\[
 \partial_d^2+2\partial_d/d+d^{-2}\Delta_{S^2}
       -2(\partial_d+1/d)\partial_u .
\]
The blank δ′ coefficient gives \(\partial_d(dH)=0\). The varied δ″ coefficient gives \(\partial_d(dH\tau)=0\). To isolate the latter test with \(u^2\chi(u/\epsilon)\) times a smooth tangential bump, χ compact and one near zero. The operator takes at most one transverse derivative, so the order-zero remainder contributes a vanishing amount. Hence **\(\partial_d\tau=0\)**. A source offset is possible if emission time is unknown. The change in travel time between two distances along a ray is zero. A regular metric cone at a fixed emission event has \(\tau\to0\) at its vertex.

For comparison, the radial ray from \(X_0=1/8,m_0=.45\) to \(Y=X_0+13/160\) and then \(Y+3/160\) in the proposed metric has delay difference
\[
 (A+B)[3/160+(m_0-X_0)\log((Y+3/160)/Y)] .
\]
It is **+.09405740** at A=B=1. The [independent integration](test_front_average.py) varies the exact isotropic vacuum ray. This fixed-coordinate example illustrates the discrepancy. The relay comparison above also cancels common changes in event placement.

With all short rays unchanged, the metric variation vanishes on every blank null vector. Testing opposite directions, axes and bisectors makes it proportional to the blank metric. Smooth relabelling adds only a coordinate change. The first Weyl variation vanishes on this patch, leaving possible Ricci curvature. See [the more general spherical consequence](sky_tide.md). This excludes the fixed linear delay prescription for the proposed nonzero tide. It gives no verdict on other ways that v4 observers could compare signals.

**Next comparison.** On the same pulse, look for a change in propagation between two points along a ray after matching the emission. A change of profile at a single directional label still obeys the identity. [Multiplying pilot readings](mark_product.md) can change their amplitude. [Two fixed appointments](paired_tide.md) already distinguish guide scattering from the predicted energy ratio. A [live charge control](live_pilot.md) changes transfer under a separate proposed action. Its free propagation and source differ from this experiment.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.front_average` from the repository root.
