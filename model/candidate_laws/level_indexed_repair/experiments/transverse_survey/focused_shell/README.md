# Measuring a boundary where the next shell can be smaller

How could an observer tell whether changing the source made the boundary of a region smaller? One possible measurement uses three surveyed volumes. In an independently calibrated proper radial coordinate, measure the volume inside the target surface and inside a surface a short distance to either side. The two differences measure the thin layers just outside and just inside the boundary. Their thickness and the spread of neighbouring radial paths constrain the area between them. This works even if successive surfaces are already shrinking.

## Which geometric premise does the measurement use?

Let $A(r)$ be the proper area of a fixed angular aperture, and $V(r)$ its enclosed proper volume. Assume that the surveyed layers have no caustic or double counting, and that volume differences equal the integrals of this same area in proper radius. For each contributing direction suppose its area density is a fixed nonnegative weight times $f(r)^2$, where $f(0)=0$ and $f$ is nonnegative and concave from the centre to the outermost sample. An alternative premise is an independently verified comparison $x^2 A(y)\le y^2 A(x)$ on the surveyed radii $0<x\le y$.

To see the implication, put $x$ a fraction $x/y$ of the way from the centre to $y$. Concavity gives $f(x)\ge(x/y)f(y)$. Both sides are nonnegative, so squaring and integrating over the same angular measure gives the area comparison. Directions can have different profiles. Inside the target, $A(r)\ge (r/R)^2 A(R)$. Outside, the inequality reverses. For $0<h<R$ define

~~~text
w_inner = h [1 − h/R + h²/(3R²)]
w_outer = h [1 + h/R + h²/(3R²)].
~~~

Integration across the two layers gives

~~~text
[V(R+h) − V(R)] / w_outer  ≤  A(R)  ≤  [V(R) − V(R−h)] / w_inner.
~~~

These factors are the integrals of $(r/R)^2$ over the two layers. An absolute volume error at each endpoint widens its difference by the sum of the two endpoint errors. Radii and thicknesses are treated as exact in the numerical examples. A native survey would also need their uncertainties. Focusing inferred in a parameter along light paths needs its own correspondence to the proper radial coordinate used for these volumes. [Formal ray, angular and shell implications](FocusedShell.lean)

## Would an instrument resolve the difference?

The [original controls](../README.md#even-positive-focusing-and-two-exact-volumes-leave-an-area-unresolved) agree on radial clocks, ranges and the enclosed volume at two radii. At $R=1$ their true areas divided by 4π are 95/128 and 97/128. Give the larger area to the 00 and 11 source settings, and the smaller area to 01 and 10. Define the contrast $C=A_{00}+A_{11}-A_{01}-A_{10}$. An additive contribution from either source separately cancels. An unknown *common positive* conversion of area units preserves its sign.

| Test at R = 1, h = 1/256 | Reading in the controls, with areas divided by 4π |
|---|---|
| Each volume reported at its true value with a stated error of at most 4π/2¹⁸ | The inferred interval for C/(4π) is approximately [0.01954, 0.04298]. |
| Allow every report itself to move anywhere inside that error budget, then propagate its reported uncertainty | Every resulting interval lies inside [0.01172, 0.05080]. All resolve the positive sign. The true value is 1/32. |
| Contracting control with transverse radius f(r) = r − r³/2, exact volumes | The inferred interval [0.24804, 0.25196] contains the true area 1/4. Shell area is strictly decreasing across this survey. |
| Defocusing control with f(r) = r + r³/2 | At exact volumes the proposed lower bound exceeds 2.2558 and the upper bound is below 2.2442. The inconsistent bounds remain detectable throughout the stated error budget. |

The intervals use independent worst-case errors with no statistical assumptions. The first two comparisons exercise a resolution test on explicit geometries. Their branch assignments and calibration belong to the controls. The numerical readings here come entirely from those control geometries. [Exact rational results](results.json) · [Verifier](check.py)

## Applying the test to the observers' records

At matched proper volume in the four source preparations, obtain area intervals $[L_i,U_i]$ from each observer survey. The contrast lies between $L_{00}+L_{11}-U_{01}-U_{10}$ and $U_{00}+U_{11}-L_{01}-L_{10}$. With a common calibration and positive entropy–area coefficient, a resolved area contrast of the opposite sign to the stationarity prediction excludes that entropy assignment at exact stationarity. A tolerated stationarity residual must also be propagated in the comparison. A compatible sign alone leaves the magnitude undetermined. A varying aperture, a source-dependent conversion, or an unmatched proper volume would change the test.

The [two-source experiment](../../source_clock_gravity/README.md) already supplies clocked source readings and a proposed entropy variation. It still needs an independently calibrated shell survey and focusing comparison on those same source preparations. The [separate four-source relay](../../cut_variance/shared/README.md) would require the corresponding signed sum over all sixteen preparations. A count of homes or paid crossings has no established proper-volume calibration on either menu.

Run `python3 -I -S -B check.py` here. From the repository's Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/transverse_survey/focused_shell/FocusedShell.lean`.
