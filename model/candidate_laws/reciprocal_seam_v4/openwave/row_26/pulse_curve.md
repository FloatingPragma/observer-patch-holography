# One two-sided comparison for three caps and a travelling pulse

**For each of the two compact pulses there is a single positive path on the effective scalar field that supplies both sides of the entropy derivative on all three caps.** Its integrated stress has that same first variation. The moving pulse leaves an empty annulus to first order during the optical comparison. Physical admission of the path at fixed proper volume and a saturated entropy bound remain separate tests.

[Pulse and measured inputs](compact_current.md) · [Original receipt](compact_current.json) · [Positive path](thermal_curve.md) · [Stress control](thermal_stress.md) · [Window checks](test_pulse_curve.py) · [Optical comparison](annular_light.md)

## 2a · Same derivative, different preparations

C compares regional entropy, D compares the smeared covariance change and the rim, and Inner and Outer compare signals. Use the common reference m★=1/2, T=m−m★, flat scalar ψ and gain Φ=mψ in the unit de Sitter interpretation. Write r for flat radius and a for areal radius. On the prepared colour paths the signs check the pulse drive kernel. The local thermal algebra and control of its preparations are supplied.

In the original experiment an unreported fair sign multiplies √t times the smooth radial solution w with initial data (0,g), supported initially at r<b. The widths are b=1/80 and 1/160. Only t≥0 is available. The covariance derivative is w⊗w. The pulse moves even though its spatial centre is fixed.

Use one larger diamond D₀ given by |T|+r<.49. Every directional delay lies between .01 and .99. For each width apply the [thermal construction](thermal_curve.md#a-single-compatible-path) there with **one positive profile w**. In each finite thermal family set the coherent amplitude covariance to Σ+t uuᵀ, with each displacement component multiplied by √[n/(n+|t|^(1/3))] before forming u. Here n is the reference mean occupation of its mode. As in that proof restrict from larger families before taking the common limit. For t<0 the change reduces fluctuations. It is neither a negative preparation probability nor a compact pulse of negative absolute energy.

The input needed for that proof is the finite coherent cost on D₀. With the [velocity moments](compact_current.md#2a--one-preparation-two-readouts) M and I,

    K = π(.49 M − I/.49) < .49 · 16π²/(105b) < 118.

Indeed g²≤b⁻⁴(1−r²/b²)² inside the pulse by z/(1−z)≥−log(1−z), and ∫₀¹x²(1−x²)²dx=8/105. The two actual costs are 43.718 and 87.446. For |t|≤25⁻³ the normalized covariance change is bounded by 2K|t|^(2/3)<.378. The relative entropy on every restriction is at most 2K²|t|^(4/3). This is a common nonzero range of positive preparations.

## Three simultaneous readings

For q=√(1−a²) each flat diamond has centre T=d=.5/q−.5 and radius S=.5a/q. At a=1/4,3/8,1/2 one has d+S<.367 and S−d−b>.100. All lie inside D₀. Each central section contains the pulse with a collar because its support obeys |r−|T||≤b.

Write u(t) for the common limiting coherent shift and ε=‖u(t)−w‖ on D₀ in the modular norm. The [restriction argument](thermal_curve.md#one-preparation-for-all-three-observers) gives ε→0 and bounds the cost change on every subdiamond by 2√K ε<22ε for ε>0. On each cap the entropy difference quotient differs from the original slope Y by at most 22ε+27848|t|^(1/3). There is no numerical rate here for ε.

The stress transfer uses the [local energy and trace bound](thermal_stress.md#why-the-rim-is-controlled). Enlarge each flat diamond concentrically to L=.39, still inside D₀. For e=u(t)−w the cost bounds π times the integral on the S ball of

    [(L²−S²)/(2L)] (|∂T e|²+|∇e|²) + e²/L

by ε². Since w vanishes on the rim, the rim contribution per t is bounded by

    (π/3) ∮ e² ≤ max(4L,2LS²/(L²−S²)) ε²/(3S) < 4.03 ε²

for nonzero ε. Use S∮e²≤∫(4e²+S²|∇e|²). The improved stress integral with the modular weight therefore differs from Y by at most 22ε+4.03ε². These controls use integrated quantities. There is no pointwise stress estimate. The same energy convergence locally on compact spacetime subsets gives distributional convergence of the stress by integrating derivatives of the squared field against smooth tests.

Thus the [original clock integral](compact_current.md) gives the derivative from **either side** on this path. The common conformal flux carries it to the static section, where Φ² times the rim area element has the same integral. With the [same reference, subtraction and scalar edge convention](shared_metric.md#3--account-for-the-whole-boundary),

    Y = π[S M − (I+M d²)/S],       aY/(2π) = E − q(E+I),       E=M/2.

| Width | Y at 1/4 | Y at 3/8 | Held Y at 1/2 | E |
|---|---:|---:|---:|---:|
| 1/80 | 11.306256 | 17.347238 | 23.897857 | 14.202166 |
| 1/160 | 22.654595 | 34.721337 | 47.814535 | 28.404333 |

## 2b · Which exterior comparisons fit?

In the reference clock orientation τ=log(mq/m★), the two null coordinates are m±r=.5 exp(τ±atanh a). The pulse primitive vanishes at both endpoints if they straddle [.5−b,.5+b]. For 1/4≤a≤.40 and |τ|≤.20 this holds with clearance above .014. Both coordinates lie in (.01,.99). This covers the [fixed-endpoint round trip](annular_light.md). The wider annulus out to 1/2 fits for −.20≤τ≤.13. At τ=.20 and a=1/2 the analytic pulse is still absent but m+r>1 leaves the prepared range.

For the one-way test from 1/4 to 1/2 with launch sine 1/2, move the launch to −.19. Write B²=(1/2)²(1/4)²/[1−(1/4)²]. Integrating with χ=atanh a gives travel time equal to the change of acosh(cosh χ/√(1+B²)), .312578. Arrival before .123 leaves room for a nearby second launch. The first-order source is zero in these open exterior windows. The softened finite-t wave need not vanish there exactly.

**Minimum remaining use of stationarity.** An [attained ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) on admitted two-sided, proper-volume-matched paths at just the first two radii would give ηδArea=−Y there, if the regional slopes transfer to those adjusted cuts. This fixes the [annular mean](compact_current.md#2b--testing-the-same-pulse-with-a-curved-ruler) E/(4η). The third entropy is a held prediction. Constant exterior response and the lapse still require the [independent vacuum conditions](../row_27/exterior.md). Neither a sign tape nor an empty source by itself supplies the area, the lapse, the strength or a freely falling probe.
