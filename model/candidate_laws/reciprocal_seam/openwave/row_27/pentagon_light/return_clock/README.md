# A matter clock driven by returning light

**The clock changes rate near the pentagon. The shift depends on how often the stock travels around the rim.** For two identical six-sided clocks the outer one runs slower by 4.85 parts per million with one field return between tours. Allow two returns and it runs slower by 77.74 parts per million. Both shifts survive a second measurement window. A different charged stock gives the same fractional prediction at fixed cadence.

This is a persistent phase from the clock's own field. Reading it as a common gravitational lapse fails two checks. The two cadences give incompatible ratios, and a static lapse producing the [measured inward acceleration](../../../row_26/vacuum_release/cone/README.md) would give the faster rate to the outer clock. This result concerns this apparatus. It leaves a common gravitational clock comparison open.

[Readings](readings.json) · [Stock paths](path.py) · [Optical prediction](readout.py) · [Marked echo](echo.py) · [Comparison](measure.py) · [Phase proof](Rate.lean)

## Keep the field running between exchanges

The [isolated switch](../../../row_26/vacuum_release/clock_gradient/README.md) holds the field still during a single exposure. Instead use the same fully enrolled Level 4 sphere, seed 2026120113, and let the field evolve between complete tours. The release is `20261203-electric-seams-v1`. The [receipt](readings.json) verifies the manifest and Level 4 archive hashes against the [optical experiment](../README.md). These are commissioned simulations.

Owners 14, 57, 53 and 228 read at faces 4, 9, 43 and 21 along the same bisector from pentagon 0. Start one tag on a neutral upper background. Use the same distant compensators, minimum longitudinal Gauss field and transverse c5 vacuum as in the release. The tag is a lower weak single $q=-3$, a colour $q=1$ or a vacancy $q=0$ in thirds of $e$.

1. Split the tag coherently between its rim site and the neighboring site outside the rim. Keep the electric shift of the split. At the end, the inverse exchange recombines the paths. The control uses the [two material quadratures](../../../row_02/dressed_charge/ECHO.md) with a calibrated local phase reference.
2. Walk the six contacts in order by full exchanges. When the tag stays on the rim it returns to its starting owner and deposits $-q C_f$, where $C_f$ is the oriented face column. On the other arm all six exchanges have zero current. The replay checks both directions and the final labels. Keep the free field parked during these six bookings.
3. Advance the field by $d=1$ or $2$ c3 comparisons. Repeat for $n$ tours. Use fresh copies for each readout. Compare a blank with no tours and both choices of starting direction. Alternate the tour direction each time, with a same-sense control. No intermediate path record survives. Grouping the bookings, the free comparisons and the reader exposures is supplied.

Write $Z_0,Z_+,Z_-$ for the complex stock fringes. The two binary means on each are $(1+\Re Z)/2$ and $(1+\Im Z)/2$. The phase is

$$
\Phi_n=\tfrac12\operatorname{unwrap}\arg (Z_+Z_-/Z_0^2).
$$

Keep every field outcome. Reversal cancels the terms odd in the loop shift. The blank cancels the parked arm phase, including a static electric energy difference. The neutral tag gives no field phase. The remaining phase requires two or more tours with intervening evolution.

## An optical forecast without a clock fit

On the same face, launch one unit electric circulation and record the signed magnetic return $B_f(k)$ in $10^{-12}$ divisions. Let $s=-1$ for alternation, $+1$ for repeated forward tours. The optical readings alone predict the complete phase series in the declared units.

$$
\Phi_n=-\frac{q^2}{2\kappa}\sum_{k=1}^{n-1}(n-k)s^k B_f(kd),\qquad \kappa=18.
$$

To see why, diagonalize $A^{-1/2}C^T C A^{-1/2}$ with eigenvalues $\lambda>0$ and normalized columns $v_j$. Let $m_j=v_j(f)^2/A_f$, $\cos\theta_j=1-\lambda_j/18$ and $\Omega_j=3\sin\theta_j$. The [free step and displacement convention](../../../row_26/vacuum_release/README.md) give

$$
 B_f(k)=-\sum_j m_j\lambda_j\sin(k\theta_j)/\Omega_j,
 \qquad |\eta_j|^2=\frac{q^2}{2\kappa}m_j\lambda_j/\Omega_j
$$

for the unit return and a stock kick respectively. In each mode a kick adds a real displacement $\eta$ and a free step multiplies it by $e^{-i\theta}$. The Weyl phase from two kicks separated by $k$ tours is $|\eta|^2s^k\sin(kd\theta)$. There are $n-k$ such pairs. Terms involving the split, the same optical markings on both arms or a common starting displacement cancel in the ratio. The count calculation instead propagates both complex amplitudes and phases at every step. An independent finite oscillator matrix test checks the two-arm amplitudes.

### Isolate the rate from the transient

Set $\delta=d\theta$ for repeated forward tours and $\delta=d\theta+\pi$ for alternation. Each mode contributes

$$
 |\eta|^2\frac{n\sin\delta-\sin(n\delta)}{2(1-\cos\delta)}
$$

to $\Phi_n$. [Lean](Rate.lean) verifies this split from the second-difference and return recurrences, and simplifies the three rate factors below. The coefficient of $n$ is the secular phase rate, in radians per tour. The rates for the whole clock are $3q^2/(2\kappa)$ times the sum of $m_j$ times the listed factors.

| Return protocol | Mode factor | Rate at 4, $q=-3$ | Rate at 9, $q=-3$ |
|---|---:|---:|---:|
| Forward, one step | $1$ | +0.74970703 | +0.74970703 |
| Alternate, one step | $-\lambda/(36-\lambda)$ | −0.15568959 | −0.15568883 |
| Alternate, two steps | $-\lambda/(18-\lambda)$ | −0.41790222 | −0.41786973 |

The forward rate is identical on every unit-area face because $\sum m_j=1-1/\sum_f A_f$ after removing the constant mode. That identity concerns the long-run coefficient. The finite-window transient can differ.

For alternation, $\pi\le\delta\le5\pi/3$. The transient in a first difference has amplitude at most $|\eta|^2$. The weights of one uniform six-sample average attenuate it by at least a factor of three since $|1-e^{i\delta}|\ge1$. Convolve that average 16 times. The 81 resulting weights suppress every transient by at least $3^{16}$. On a hexagon $\sum m_j\lambda_j=6$ and $\lambda_j\le9$, so Cauchy–Schwarz gives $\sum|\eta_j|^2\le q^2\sqrt8/(2\kappa)$. This bounds the remaining bias and keeps every alternating phase difference within $(1+\sqrt3/2)q^2\sqrt8/(2\kappa)<\pi/2$. The forward control checks the unwrapping branch separately against its finite pulse data.

## What the held counts resolve

Take phases 0–81 for the first estimate and 82–163 for the second. All rates are inferred from count differences. To compare identical clocks use the magnitude of the rate. Converting radians per tour to radians per field appointment divides by $d$ at both stations.

| Stock | Steps | Predicted outer / inner, faces 9 / 4 | Held simultaneous interval |
|---|---:|---:|---:|
| Weak lower | 1 | 0.999995151 | 0.99999327–0.99999705 |
| Weak lower | 2 | 0.999922264 | 0.99992147–0.99992308 |
| Colour | 1 | 0.999995151 | 0.99998178–1.00000857 |
| Colour | 2 | 0.999922264 | 0.99991724–0.99992737 |

If these were ratios of a common static lapse, the [release comparison](../../../row_26/vacuum_release/clock_gradient/README.md#the-observers-and-the-standard-of-comparison) with $R_i=\sqrt3$, $R_o=2\sqrt3$, $c^2=1/6$ and inward acceleration $C/R^2$ would require $C=\log(\nu_o/\nu_i)/\sqrt3$. The two weak-tag intervals give **−3.89 to −1.70** and **−45.34 to −44.41** in units of $10^{-6}$. They exclude positive attraction in this identification. The sign of the [actual packet response](../../../row_26/vacuum_release/cone/README.md) is positive at both faces.

### Time the same optical interval

The [matched shorter arcs](../optics/README.md) are 9 → 429 and 16 → 31. At both stations the signed marks are confirmed at 6 and 7, then 13 and 14 on return. The opening is 30°. Replay the same launch and opposite reply on both arms at these measured timings. This is a synchronized replay of the marked drive. The detector does not independently trigger an unobserved quantum feedback operation.

The raw complex stock fringe changes by up to 0.266 with the marks. Each of the eight marked clock measurements still agrees with its unmarked phase forecast after reversal and blank subtraction. At a fixed cadence both endpoints agree on the phase magnitude during the fourteen comparisons. Comparing **face 9 minus face 16** gives **−98.13 to −93.77** microradians with one return and **+74.75 to +80.35** with two. The sign reversal at equal elapsed appointments distinguishes a response to returning waves from an extra common travel time. The comparison uses a booked exchange calibration. No conversion to a proper clock follows.

### Resolution and replay

The 20,712 quadrature settings each use $2^{48}$ ideal independent trials simulated by binomial sampling, seed 612204. Probabilities are rounded to eight decimal places before sampling. A simultaneous Hoeffding bound for 30,000 settings gives failure probability at most 1%. Add the rounding error before propagating the two-dimensional error disk through the phase and differenced weights. The rates include the transient bound. This tests ideal resolving power. There is no physical implementation or single-copy sensitivity claim.

From RER with the neighboring Collider checkout run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.return_clock.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/return_clock/test_clock.py
src="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/return_clock/Rate.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$src")
~~~

Use `--counts` in place of `--verify` for the complete unmarked histories. The signed pulse followed by phase counts in receipt order is hashed at each station as row-major little-endian signed 64-bit integers. Marked counts appear in the receipt.
