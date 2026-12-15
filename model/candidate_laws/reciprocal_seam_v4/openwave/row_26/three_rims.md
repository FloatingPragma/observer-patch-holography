# Three rims and two entropy inequalities

**There is a shorter static test of gravity.** Weigh one compact pulse. On the same source and blank, obtain two angular averages and one endpoint comparison. If the vacuum saturates a fixed-volume entropy bound on the exterior local balls, it is enough to check the bound on one side of the drive in **two frames**. These inputs force the extra inward acceleration throughout the band. No direct measurement of the acceleration or reconstruction of all ten curvature components is required.

[Finite implication in Lean](ThreeRims.lean) · [Forecasts and controls](three_rims.json) · [Calculation](three_rims.py) · [Independent checks](test_three_rims.py) · [Two-rim route](turn_band.md)

**For an array that records only the landings**, [two launches at different angles](two_launch.md) replace both sums and the endpoint ratio. The arrival directions and clock ratios are then independent predictions. The same local bounds are needed at rest and at the specified boost.

## 2a · Exactly what the observers compare

1. D weighs the [compact pulse](shell_readout.md) by its stress. C compares the entropy response of enclosing regions. On this prepared scalar family the weighted difference is \(\Delta W=\pi E\Delta x\), where \(x=1/\sqrt{1-r^2}\). Before the optical trials fix the positive [physical area gain](shell_scale.md) η independently. The predicted coefficient is \(T=E/(4\eta)=\Delta W/(4\pi\eta\Delta x)\).
2. Inner, Middle and Outer identify spherical rims at \(u=1/4,\ w=3/8,\ v=1/2\) by circumference in common horizon units. Record a direct outward path at fixed launch sine 1/2, with azimuth Φ and direction θ from outward radial reported along it. Use the [spatial comparison](spatial_band.md) \(J_{ab}=\int_a^b\cot\theta\,d\Phi\) separately between the first two and last two rims. Keep the complete angular coverage, including losses. The two numbers summarize a track. Three isolated direction readings do not supply the integrals.
3. Compare the endpoint sine ratio \(Z=(v/u)\sin\theta_v/\sin\theta_u\). On a null geodesic it equals \(N_v/N_u\) for lapse N. Alternatively use two tagged pulses on a repeatable path and take the received interval divided by the sent interval, on the respective proper clocks. Origins cancel. Stable local clock gains cancel from the change of log Z. [Gain drift](interval_gain.md) has to be bounded independently. With this second option the two J measurements need only a direct outward spatial track on the same static section.
4. On the **same empty exterior**, at every radius use local small balls at rest and in one frame with a fixed nonzero radial boost. Bound the first change of the entropy plus η times the whole physical area at fixed proper volume as described below. A structural proof of the two bounds on this family can replace repeated measurements.

Each observer uses their own continuing records including waits, or modular flow calibrated to them. Use exchanged tags, fresh copies for disturbing measurements and stationary alignments. In the [prepared support window](../row_27/pulse_window.md) the reference labels −.195 and −.190 for emission leave time for both one-way paths. At sine 1/2 the blank trip takes .312578 in that coordinate. Its additive origin is immaterial. Stationarity of the matched exterior response is an assumption independent of the support window.

## 2b · The implication

Assume a common smooth stationary spherical metric \(-N^2dt^2+dr^2/F+r^2d\Omega^2\), shared light and free motion, \(N,F>0\), and the supplied unit de Sitter reference \(q^2=1-r^2=N_0^2=F_0\). Take the first **right** response δ at fixed areal r, with a differentiable extension for the kinematic identities. Put
\[
 m=-r\,\delta F/2,\quad n=\delta\log N,\quad
 D=-r^2\delta(d^2r/d\tau_{\rm body}^2)
    =r^2q^2 n'+2r^2m/q^2 .
\]
The body is released at rest and uses its own proper time. Write \(K_{ab}=[r/q-q/r]_a^b>0\). The [two angular means](spatial_band.md) measure
\[
 M_{ab}=\frac{\delta J_{ab}}{K_{ab}}
       =\frac{1}{K_{ab}}\int_a^b m\,\frac{dr}{r^2q^3}.
\]
Use the following three comparisons. **Even the indicated inequalities suffice** with the exact entropy signs.
\[
 \boxed{M_{uw}\ge T,\qquad M_{wv}\le T,\qquad
       \delta\log Z\le (8/5)\,T.}
\]

Here are the precise entropy premises. As in [the local ball derivation](pressure_balance.md), let b be the right derivative of \(S+\eta A\) at fixed proper volume divided by \(4\pi\ell^4/15\) in the shrinking-ball limit. Use the same vacuum subtraction and matched orthonormal frames. The [OPH small-ball identity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160) requires the leading matter term to vanish on this open collar and both remainder terms to be \(o(\ell^4)\). Take the drive derivative first. For the rest frame and \(U=\sqrt{1+a^2}\,e_0+a e_r,\ a\ne0\), static spherical geometry then gives
\[
 b_0=-2\eta m'/r^2,\qquad
 b_U=-2\eta\left[(1+a^2)m'/r^2+a^2(D-m)/r^3\right].
\]
It suffices that \(b_0\le0,\ b_U\le0\) throughout. For example a [right-sided physical ceiling attained at the blank](SteadyBounds.lean#L13-L35) in each frame implies these signs. This is a restricted version of the [entanglement equilibrium hypothesis](https://arxiv.org/abs/1505.04753). The [attained information bound on colour triples](class_screen.md) has a different construction. Identification of its unresolved entropy with a physical area on these local balls remains open.

**Proof.** The rest sign gives \(m'\ge0\). Consequently \(T\le M_{uw}\le m(w)\le M_{wv}\le T\). With positive weights and continuity both intervals must have \(m=T\) everywhere. The moving sign now gives \(D\ge T\). Subtract the predicted lapse change \(n_T=T[1/(u q_u^2)-1/(rq^2)]\). Directly,
\[
 (n-n_T)'=(D-T)/(r^2q^2)\ge0.
\]
Its endpoint increment is at most zero by the third comparison. It is constant. Thus **\(D=m=T\)** throughout, forcing the extra inward response \(E/(4\eta r^2)\) and \(d(\delta V)=4\pi T\,dx\). This proves the difference of the enclosing entropy balances. Absolute balance needs one independent reference value. The [Lean theorem](ThreeRims.lean) checks this argument from the derivative relations, signs and primitive increments. The geodesic, optical and local-ball identifications remain physical inputs.

## What can go wrong?

* **Unidentified middle rim.** A conformal change with \(\psi=(r-u)(v-r)/r\) preserves all optical observations and both endpoint radii. It even [passes both local signs](tangent_sign.md). For T=1 the corrected means are .970950 and 1.049238. Treating the displaced middle detector as fixed gives two spurious ones. One alternative is to survey its new radius from independently calibrated crest spacings, \(w/u=(\Delta\tau_w/\Delta\tau_u)\sin\theta_u/\sin\theta_w\). Subtract the blank integral \(\int dr/(rq)\) to this measured split on each arm before differencing. This cancels first-order rim motion.
* **Lapse variation.** Adding \((r-u)(v-r)\) to n leaves both means and the endpoint comparison unchanged. It violates the moving sign and changes the held middle redshift by 1/64 per drive unit. This control excludes a proof from the rest bound alone with only these three aggregates.
* **Resolution.** Propagate [angular bin and derivative errors](spatial_band.md) and the independently bounded range of T through all three comparisons. With exact signs, finite errors can constrain means. Intervals straddling equality do not prove the exact inequalities or bound unresolved endpoint spikes. To use the exact result one needs a structural equality, certified signs or control of the limiting response.

## Independent predictions

On the wide pulse the required η multiples of \((\delta J_{uw},\delta J_{wv},\delta\log Z)\) are (5.493534, 3.241097, 5.680867). The narrow pulse doubles each. Exact agreement implies \(\delta\log(N_w/N_u)=64T/55\) at fixed w. Keep a launch at sine 1/3 in reserve. The predicted landing azimuth is .177755 on the blank with derivative .766151 T. The [two-angle and clock test](../row_27/optical_rings.md) explains how to hold out another route on shorter bands. A common effective geometry must also predict the independently timed light. These are predictions for the stated domain.

**Current v4 evidence.** The calculations compare supplied metrics and the conditional scalar pulse. The [local guide](turn_pair.md) measures calibrated pitches and the [registered counters](joint_counters.md) distinguish source changes. No matching angular survey, physical entropy bounds or unfitted η have been recorded on this pulse. Both gravity rows stay open.
