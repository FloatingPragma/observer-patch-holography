# Repeated spectra on the same receiver clock

Bernhard’s [single-epoch comparison](README.md) admits a power remapping of spectral redshift even when a stationary observer measures the first redshift drift of every comoving source. A second derivative can distinguish the two geometries on the same receiver clock. At spectral redshift 4 the predicted difference over ten Julian years is only −2.59 × 10⁻¹¹ cm/s in velocity-equivalent units on the registered dust-plus-vacuum example. The signed difference changes sign between the sources at 1 and 2.33. [Numerical light flights](repeat-epoch.json)

## What the two observers compare

Assume two smooth, spatially flat expanding FLRW comparisons, comoving sources, radial null propagation, a fixed spectral remapping, and one receiver clock calibrated at the reference epoch. Use proper time `t` in the first geometry, normalized scale factor `a=1` at that epoch, and `1+z=(1+s)^b`. The spectral reader returns `s`. Its geometry has expansion rate `H`. At the reference reception the ordinary interpretation uses the unique rate function supplied by the radial distance curve, `H_eff(s)=H(z)/[b(1+s)^(b−1)]`. The test permits this flexible comparator. The observed sources keep their comoving addresses between light flights. [Distance and first-drift assumptions](drift_control.py) · [Redshift drift](https://arxiv.org/abs/astro-ph/9802122)

Let η be conformal time in the first geometry and define the ordinary scale factor at the same η by $\tilde a(\eta)=a(\eta)^{1/b}$. The light-path integral to each source is unchanged in this correspondence. Every ratio of the two ordinary scale factors equals the spectral ratio of the original flight. The ordinary receiver’s proper time `T` obeys

$$\frac{dT}{dt}=a^{1/b-1}.$$

Differentiating $\tilde a$ with respect to `T` gives exactly the ordinary rate fixed by the distance data. Thus this correspondence reproduces **all** spectral histories when receivers compare events at equal conformal times and allow the stated change of clock. At the reference reception `T'=1` and `T''=(1/b−1) H₀`. Using the same numerical proper-time increments on each receiver’s independently calibrated clock then gives

$$\dot s_{\rm remap}=\dot s_{\rm ordinary},\qquad
\ddot s_{\rm remap}-\ddot s_{\rm ordinary}=(1/b-1)H_0\dot s.$$

One nonzero first drift is sufficient to distinguish any fixed positive `b≠1` with ideal second-derivative data and the stated clock identification. The residual vanishes at a source with zero first drift. If all first drifts vanish on an interval at the reference epoch, the ordinary redshift-drift equation implies `H(z)=H₀(1+z)` on its redshift image. Exact coasting throughout the flights gives constant spectral ratios at every reception. If the receiver can freely relabel its time, the conformal correspondence gives the full ambiguity.

At the registered rates, a clock that matches the opening tick rate and accumulates 1.55 milliseconds of quadratic offset over ten Julian years reproduces the second-order spectral difference. Its fractional rate changes by about 9.85 × 10⁻¹². Detecting the cosmological residual requires an independently stable receiver clock over the full baseline.

## Numerical test

The replay solves the proper-time and null-distance integrals separately in each geometry at 40 decimal digits. The observable is the difference of the two later spectral readings of the same comoving source, referred to their equal opening readings. It uses the externally supplied matter fraction and retrospective exponent in the single-epoch comparison. For `b=1` both flights coincide. With `b=0.98579` and spectral redshifts 0.295, 0.934, 1, 2.33 and 4, every signed ten-year difference agrees with its quadratic forecast to relative error below 10⁻⁶. Exact de Sitter and ordinary-clock controls provide analytic comparisons for the solver. These are geometry forecasts. The [paired field and clock experiment](same_flight/README.md) measures what one finite Reciprocal Seam preparation can supply. [Solver](repeat_epoch.py) · [Tests](test_repeat_epoch.py)
