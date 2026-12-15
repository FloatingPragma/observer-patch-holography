# One central comparison and the missing radial term

**A spherical source needs fewer observations than a tensor reconstruction.** At one release epoch the central boundary comparison supplies the spatial term. One radial contraction supplies the rest. Neither an exterior vacuum field equation nor a static interior is necessary for this implication.

[Conditional outputs](pressure_balance.json) · [Source and comparison metrics](pressure_balance.py) · [Tests](test_pressure_balance.py) · [Lean proof and uncertainty](PressureBalance.lean) · [Two-clock version](clock_balance.md)

## 2a · Same material, same regional observations

Keep the [compact scalar comparison](moving_pulse.md) at the same central epoch τ=0 and the [unit de Sitter reference](cap_curvature.md), c=ℏ=1. D weighs the pulse by the velocity covariance. C compares entropy on the enclosing balls. The pulse is inside the rims on the comparison slice. The first variation of its stress vanishes near each rim. The derivative in the drive is taken first, before any limit of smaller local balls. This is a construction in the supplied field. Its physical realization and motion of the entropy register with the region remain hypotheses.

For areal radius r put \(q=\sqrt{1-r^2}, x=1/q\). At fixed reference proper volume read the matter entropy slope Y and the whole-boundary area slope A. Define

\[
 W=rY/(2q),\quad V=-rA/(2q),\quad R=W-\eta V.
\]

The field calculation gives \(W=\pi(Ex-\text{constant})\), hence \(W_x=\pi E\). A common epoch and source are essential. For the wider preparation the [record](pressure_balance.json) gives E=14.20216630. From 1/4 to 3/8 and 3/8 to 1/2 the two W differences are 2.04902031 and 3.39006551. Both give the same E. Entries for unmeasured geometry are empty.

Use a smooth shared spherical description \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\) with matched areal radii, calibrated clock and light observations, and timelike geodesic release. The [volume conversion](shell_readout.md) makes V the proper volume change at fixed areal radius. Differentiating the radial integral gives \(V_x=4\pi m,\ m=-r\delta F/2\). This is a geometric identity, independent of field equations.

## 2b · The radial comparison

At each rim let n and e denote the local time and outward unit vectors. Compare three **small local balls** with time directions n and \(u_\pm=\sqrt{1+s^2}\,n\pm s e\), \(s\ne0\). These differ from large boosted balls centred at C. Define \(b_u\) as the limit of the fixed-volume residual \((\delta S_u+\eta\delta A_u)/(4\pi\ell^4/15)\). Require vanishing leading matter entropy there, for example by the calibrated stress correspondence in the empty collar. Use geodesic rest balls with vanishing reference extrinsic curvature at the centre. Require the controlled area expansion on those same balls. With these inputs the [small-ball identities](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) give \(b_u=-\eta\,\delta G_{uu}\) with matched unit normalization and vacuum subtraction. Form

\[
 B=\frac{b_++b_--2(1+s^2)b_n}{2s^2}=-\eta\,\delta G_{ee}.
\]

The flux cancels. The radial metric identity \(G_{ee}=(F-1)/r^2+2F\partial_r\log N/r\) and the initial acceleration \(a=-F\partial_r\log N\) imply \(D=-r^2\delta a=m+r^3\delta G_{ee}/2\). Both identities hold with time dependence. This yields

\[
 \boxed{R_x+2\pi r^3 B=\pi(E-4\eta D).}
\]

Therefore zero on the left predicts \(-\delta a=E/(4\eta r^2)\). [Lean](PressureBalance.lean) proves the algebra and the bound on the absolute acceleration error, \((|R_x^{obs}+2\pi r^3B^{obs}|+\epsilon_R+2\pi r^3\epsilon_B)/(4\pi\eta r^2)\), conditional on fixed E, η and radii. Include field, calibration, derivative and finite-size errors separately.

**How to discharge it.** Prove the [saturated fixed-volume ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) with one independently fixed area coefficient on the central family and on these local variations. Then each term vanishes. Alternatively measure their combination from independent registers. Defining the area by the desired entropy loss would insert the result. A [clock test](clock_balance.md) can replace the local tilted surveys. Neither procedure requires directly resolving the final pull.

**Finite scope.** Integrating over x gives \(\Delta R+2\pi\int r^3 B\,dx\). A zero integral fixes the x-weighted mean of D. It fixes every point given continuity and one sign of the combined residual throughout. Without that sign use all prefixes, a refinement bound, or another structural extension. No exterior control follows from two endpoints alone.

**Control.** The matched and reversed comparison metrics have identical m and central entropy, hence zero central residual, yet D has opposite signs. The unchanged metric has zero D. A lapse-only response can also satisfy the combined equality with a nonzero central residual. The inverse-square reading and a proof of separate entropy stationarity are different conclusions.
