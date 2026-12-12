# Can an unknown clock rate or radius rescue the area comparison?

**For an inward release, the optical survey must change.** This follows from the two regional entropy readings if they satisfy the fixed-volume premise. Neither the choice of radial coordinate nor the unknown rate of the clocks can remove the required change. If the optical survey stays flat, matching the entropy requires an outward acceleration somewhere in the annulus. The [held preparation](../NOTE.md) supplies a test on a particular pilot and hand. It gives the flat answer on that interface.

[Finite implications](Survey.lean) · [Two exterior instruments](compare.py) · [Readings and comparison fixtures](readings.json) · [Independent checks](test_optical_annulus.py)

## What the observers compare

Take the central held pattern with either sign, total probability $p$, and otherwise the retraced blank. The observers have no source label. As in the [two-boundary calculation](../../../../../../../../experiments/modular_monopole/README.md#from-an-area-survey-to-attraction), take derivatives at zero in $p$. The two nested disk groups read the increment of entropy above their own blank. Call the slopes $\sigma_a,\sigma_b$. To use them as regional entropies on round cuts requires a physical correspondence. Because the blank-subtracted increment vanishes at every blank cut, a smooth first-order shift of the boundary adds zero to its first variation. A discrete change of the available algebra or a non-subtracted entropy requires separate accounting.

Exterior observers compare the timing of reciprocal short flights, both radially and along the shell. Bring all times to one reference hand using ratios of successive tick intervals exchanged by stationary neighbours. A common rate error is allowed. Call the fractional changes in optical time per radial interval and per angular interval $s,t$. Only intervals enter, so the stations need no shared time zero. This is a test of a **single** light channel and a static interpretation of the records. A shared comparison calendar suffices to tabulate the signals. Identifying those counts as calibrated optical time remains a premise.

## Eliminate both the interior and the radial labels

Grant a weak static reconstruction about a flat blank with three spatial dimensions. In units of the blank signal speed, let $h$ be the fractional change of proper radial thickness, $x$ the change in areal radius at fixed station labels and $\phi$ the change of log lapse. A common metric gives

$$
 h=s+\phi,\qquad x=R(t+\phi),\qquad g=\delta a_r/c^2=-\partial_R\phi .
$$

The last equation is the initially stationary geodesic comparison, with **outward positive**. Observer clocks can be used for this initial acceleration since its blank value is zero. For a static first-order perturbation the same equations hold for the spherical means if both tangential directions are averaged. In that case $x/R$ is one quarter of the mean spatial metric perturbation traced over those two unit directions. The derivative of a tangential relabelling contributes a surface divergence with zero integral. A single planar chart does not establish that angular coverage.

Write $u_R=\delta V_R/(4\pi)$. At fixed labels $\delta A_R=8\pi R x_R$. Moving the cut to match volume subtracts $2\delta V_R/R$ from this area change. With independently calibrated positive entropy density $\eta$ and residual $e_R=\sigma_R+\eta\delta A_R|_V$, the [fixed-volume premise](../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) gives

$$
 R(\sigma_R-e_R)=8\pi\eta(u_R-R^2 x_R).
$$

The derivation uses no identification of message capacity with area at fixed labels. Subtract the two endpoints and use the spatial volume element only in the intervening shell. Then

$$
\begin{aligned}
 J&=\frac{b(\sigma_b-e_b)-a(\sigma_a-e_a)}{8\pi\eta}
   =\int_a^b(R^2 h+2Rx)\,dR-[R^2x]_a^b
   =\int_a^b R^2(h-x')\,dR,\\
 J&=O+P,\\
 O&=\int_a^b R^2(s+2t)\,dR-[R^3t]_a^b,\qquad
 P=\int_a^b R^3g\,dR .
\end{aligned}
$$

The optical reading needs no numerical differentiation. A first-order displacement $w(R)$ of station labels adds $w'$ to $s$ and $w/R$ to $t$. These cancel exactly, as does a common added constant in $s,t$. The sign test uses no assigned lapse profile. The unknown inner volume has dropped out. This is a necessary difference of two balances. Establishing both balances still needs one absolute anchor.

**Finite version.** Join adjacent stations with blank radii $l,r$ by a strip whose optical radius is linear in optical radial length. If the change of integrated optical radial length is $L$ and the changes of optical radii at the endpoints are $u,v$, the strip contributes $(l^2+lr+r^2)(L-v+u)/3$ to $O$. This is the first variation of the volume of a spherical frustum less the change of the Euclidean comparison volume, divided by $4\pi$. Equivalently it integrates $R^2[s-(Rt)']$ for constant radial stretch and linearly changing optical radius. The same finite identity applies to the proper survey. With other interpolations, include the strip errors. [Lean](Survey.lean) checks this algebra, the label cancellation, the lapse decomposition and the implications for finite sums. The tests check arbitrary station shifts and directly differentiate a nonlinear annular volume.

## A quantitative test without seeing the pull

Let $D=b\sigma_b-a\sigma_a$. With exact balance, an inward or zero radial release throughout the annulus requires $O\ge D/(8\pi\eta)$. If the static compact branch also gives $g=-\mu/R^2$ with the same $\mu=2J/(b^2-a^2)$, then $P=-J$ and **$O=2J$**. The weaker inequality requires neither vacuum pressure nor this value of the coupling.

At period 384 the [independent disk replay](../smooth.json) gives area-equivalent blank radii 8.15077 and 16.02010 and slopes 252.2493 and 499.3087 nats per unit probability. The script counts all 241 and 931 blank faces, including those whose oblique axial coordinates exceed the disk radius, and restores the factor $\pi\sqrt6$ from the stored slopes. It obtains $D=5942.9480$ and $\eta J=236.4624$ at zero residual.

* An inward release requires $\eta O\ge236.4624$. Since $|O|\le 2b^3\max(|s|,|t|)$, some fractional optical slope has magnitude at least $0.0287565/\eta$ in any radial gauge.
* Flat optics with exact balance instead requires $\max g\ge 4J/(b^4-a^4)=0.0153916/\eta$. This is outward.
* Flat optics and nonpositive release together require $\max(|e_a|,|e_b|)\ge245.8723$ nats per unit probability in the ideal survey. For total additional error at most $q$ in the units of $D$, replace $D$ by $D-q$ in the lower bounds. All physical calibration, shape and interpolation errors must be included.

These are derivative thresholds. The [finite-probability limit](../NOTE.md) prevents reading them as the change on a typical occupied trial. No numerical $\eta$ has been selected.

## Test the same apparatus on both source signs

Use stations at axial faces $(k,0)$, $8\le k\le16$, on fresh copies. Add a second translated [tag and parking inventory](../loop/NOTE.md) at the station. Its paths and stocks are disjoint from those of the holding controller. The station can send a closed unit circulation of either sign in 38 full exchanges. The checks include the parked and retraced arms. The station inventory is present on the instrument copies only. Its static gradient is common to all source arms and the displacement and covariance comparisons use no change in that gradient. All reports are at completed holds, without access to intermediate controller actions.

**Travel.** Record magnetic flux after the two opposite launches at the adjacent radial faces and the perpendicular offsets $\pm(-1,2)$. The replay advances both the hold and the probe with integer numerators in units of $9^{-n}$ for twelve comparisons. All 54 choices of launch station, polarity and source arm give the same traces after reversing the launch sign where applicable. The first radial value is $1/3$. Moving the target out one pitch moves its first nonzero reading from one to two comparisons. The perpendicular targets also respond at two. The [independent wave recurrence](../../../../ticks/flash.py) gives the same traces. Short-range arrival bins alone do not calibrate the long-wave speed. The pitch addresses label instruments. The disk radii in the geometric test come from area-equivalent face counts and do not equal those address numbers.

**A local phase hand.** Split the station tag coherently as in the [hold calibration](../loop/NOTE.md). On its active arm write one unit loop and its negative $n$ comparisons later. Record the two binary quadratures after recombination. Reverse both writes on new copies and include a retraced control. Denote the three complex means reconstructed from the binary probabilities by $Z_+,Z_-,Z_0$. All outcomes count. The geometric mean on the branch continuous from zero gives

$$
 \sqrt{Z_+Z_-/Z_0^2}
 =\exp\left[\sum_{j\ne0}\frac{\lambda_j}{36\Omega_j P_{\rm side}^2}
       (e^{-in\theta_j}-1)\right].
$$

Indeed an active kick of amplitude $d_j$ ends with residual $d_j(e^{-in\theta_j}-1)$ and Weyl phase $-|d_j|^2\sin(n\theta_j)$. Cross terms with the split seam and any common displacement are linear in the signed kick and cancel. At exterior stations the held displacement contributes no phase even before the two signs are combined. The script independently evolves both coherent arms, with the actual split seam, drive, retrace and static parking phase. It assumes the same coherent control, erased path records, binary analyzers and paired booking schedule as the hold calibration. Compare the identical phases at the two endpoint stations. The one-comparison phase is $-1/18$ radian with visibility 0.97321. For two comparisons it is $-11/162$ with visibility 0.91701. A separate test recovers these phases from the local retarded commutator. The hand distinguishes the two lags but is dispersive. Its calibration does not establish a proper clock.

The [exterior intertwining](../../../../../../../../row_27/phase_source/stationary/held/NOTE.md#what-the-controls-decide) extends equality to all completed-hold pilot readings and exterior tag measurements in its domain. Source preparation may be mixed because the exterior distributions agree on each arm. The pulse itself may pass through the centre. An active contact there, access to the controller, or coherent comparison of different source programs is outside this argument.

On the identification of this entire pilot response with the optical channel and these paired comparisons with its clock, $s=t=0$. Therefore even allowing an arbitrary hidden lapse cannot make the stationary slopes imply inward acceleration throughout this annulus. A finite selection of zero readings alone would not establish this conclusion between stations.

## What the controls distinguish

Three comparison geometries enter the replay, with $\eta=1$ only for the unit convention of these synthetic controls. They are analytic fixtures, not additional observations.

1. Set $h=\mu/R$, $x=0$, $\phi=-\mu/R$. It gives inward release and $O=2J$. A quadratic relabelling and a clock rescaling leave it unchanged.
2. Set $h=\phi=\mu/R$, $x=\mu$. It gives the same $J$ with zero optical response and outward release. A clock ratio would distinguish this conformal change.
3. Inside each strip take $h=x/R=\phi=A\,16y^2(1-y)^2$ with $y$ the fractional radial position. Even the clock changes at **every sampled station** vanish, while $J=3\int R^2\phi\,dR$ can be set to the required value. The period-384 control takes $\eta A=0.1242321$. Its acceleration changes sign inside each strip. This is why unresolved clock profiles can hide volume from a finite survey but cannot hide a uniformly inward branch when the full light channel is unchanged.

This excludes a specified common interpretation of the completed-hold records. The candidate still needs a shared calibrated physical geometry, the appropriate regional entropy and an accounting of the controller and stress on that same construction. No direct measurement of a tiny final pull would be necessary if those premises implied the observer readings.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.survey
d="${p//.//}"
python3 -B -W error -m "$p.compare" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Survey.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
