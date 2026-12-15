# Two local clocks can replace the moving survey

**Two nearby reflections give both the radial length response and the local clock response.** This is a minimal clock supplement to the [central entropy comparison](pressure_balance.md) for a spherical release. X alone cannot separate the two responses, even with perfect radial timing. No shared time coordinate has to be read.

[Calculation on test metrics](clock_balance.py) · [Control records](clock_balance.json) · [Tests](test_clock_balance.py) · [Finite implications](ClockBalance.lean) · [Registered pair](../row_27/paired_returns.md)

For a stationary band the [finite clock average](band_clocks.md) avoids a derivative across neighbouring radii.

## 2a · Six local entries

X marks two outgoing signals and their two returns. Y marks the corresponding two prompt reflections. Match each signal by its origin. X and Y hold areal radii r and r+h, surveyed independently. Each uses their own continuing written records, including any waits, or a modular interval calibrated to those records. Supply a reproducible source and a matched reference. Correct or bound any turnaround time and latency. An extra wait changes a range.

| Report | Owner | Interval |
|---|---|---|
| L | X | Between sends |
| M | Y | Between reflections |
| R | X | Between receipts |
| ℓ | X | Mean of the two send-to-receipt intervals divided by two |

Let δ be the source derivative around the blank. Set
\[
 z=\log[M/\sqrt{LR}],\qquad J=\lim_{h\to0}\delta z/h,\qquad
 e=\lim_{h\to0}\delta\log\ell .
\]
Use matched reflection events and take the short-spacing limit as well. **Subtract the blank before dividing by h.** Clock origins disappear. Even different unknown fixed multipliers from local records to proper duration cancel if stable on both arms and across the local intervals. A source-dependent rate still needs independent calibration. The pulse experiment must resolve both delays, with a controlled refinement if a continuum limit is claimed.

## 2b · From the clock comparison to release

Assume a smooth spherical geometry shared by the signals, areal survey and free probe. In a local orthogonal chart write \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\). To compute the prediction, label the reflection by t and set \(B=1/(N\sqrt F)\) at X. The two X events are \(t_\pm=t\pm hB+O(h^2)\). For infinitesimally spaced reflections,

\[
 d\tau_X^\pm/dt=N[1\pm h(\partial_t B+B\,\partial_t\log N)]+O(h^2),
 \qquad d\tau_Y/dt=N[1+h\,\partial_r\log N]+O(h^2).
\]

The two travel terms cancel in z. Also \(\ell=h/\sqrt F+O(h^2)\). On the unit de Sitter blank \(q^2=1-r^2=N_0^2=F_0\), this gives \(J=\delta\partial_r\log N\) and \(e=-\delta F/(2q^2)\). A timelike geodesic initially at rest has areal acceleration \(a=-F\partial_r\log N\) on its own proper clock, even for a changing metric. Hence

\[
 \boxed{D=-r^2\delta a=r^2(q^2 J+2r e)},\qquad
 m=-r\delta F/2=r q^2 e.
\]

For a general stationary blank use its measured \(F_0\) and \(\partial_r\log N_0\) in the product derivative. No time coordinate enters the reports. A shifted field phase or a scheduling index alone gives neither interval. At finite pulse spacing the first comparison approaches a time average. The second uses the two endpoints. For a smooth response the difference from a common midpoint shrinks quadratically with the spacing. At finite h one must also bound the spatial remainder. Differencing errors in z are amplified by 1/h.

## The minimal holographic check

On the [same spherical caps](pressure_balance.md), the weighted entropy derivative is \(W_x=\pi E\) and the volume derivative \(V_x=4\pi m\), with \(x=1/q\). At each radius test

\[
 W_x-\eta V_x=0,\qquad r q^2 J-(1-3r^2)e=0.
\]

The first follows from a common calibrated saturated entropy budget on these proper regions. The second checks that the same length response predicts the clock gradient, with zero exterior radial Einstein response. Together they give \(D=E/(4\eta)\). If only the release is required, subtract \(4\pi\eta r\) times the second residual from the first. The result is \(\pi(E-4\eta D)\). A cancellation alone cannot prove each premise. Derive the two from independent records or a theorem on those records. Choosing η from D would fit the strength.

The geometrical test can also be used by itself with an independently weighed E and independently derived G. Use \(D=GE\) across the band or a proved [extension from fewer comparisons](one_ricci.md). One radius determines one local response.

## Why both clocks matter

* Changing \(N\) to \(N\exp w\) and \(F\) to \(F\exp(-2w)\) leaves radial paths unchanged. Take w zero on X, with arbitrary radial derivative there. Every return on X remains unchanged while the free acceleration changes. A second local clock or an equivalent independent observation is essential in this class.
* On a time-dependent control \(N=q,\ F=q^2\exp(-2\epsilon t/r^2)\) the instantaneous drive response of the acceleration at t=0 vanishes. Using only M/L gives the spurious D=1 in the local limit. The reciprocal check gives zero. With h=.002,.001 and linear extrapolation the single-direction estimate exceeds .99996 at all three radii and the paired absolute estimate is below \(10^{-8}\). Controls with the same radial-length change give D=+1 and −1 within .00004. These are numerical checks on supplied metrics.
* A Y clock gain changing as \(\exp[\epsilon h/(r^2q^2)]\) on a fixed geometry imitates D=1 even with both legs. Check local calibration under the intervention. The numbers above establish the comparison's sensitivity, without measuring a gravitational response of v4.
