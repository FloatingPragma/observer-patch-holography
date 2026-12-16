# Return times predict opposite signs for two held stations

**With prompt flat flight and shared directional calibration, the change at lower detector 2996 must be negative for face 45 and positive for face 47.** This works for every spatial placement compatible with eight return bins and the clock calibration, including mirror placements. No elevation or synchronized clock origin enters. These are predictions for a proposed registration between two instruments.

[Bounds](flight_baseline.json) · [Calculation](flight_baseline.py) · [Bin and sign checks](test_flight_baseline.py) · [Four-tap test](four_taps.md)

## 2b · Determine the sign before reading any pulse taps

Use the [signed beacon and mirror trials](../row_27/centre_beacons.md) with matter held. These are simulated follow-ups on Level 3 of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135. Observer 346 at face 127 gets four-count round trips to all four faces below. Two launches separated by 64 local writes give two arrivals 64 central writes apart. Allow one bin at each end of each interval as in that experiment. Thus the ratio of tick durations lies in \([1/\sigma,\sigma]\), \(\sigma=65/63\). The [return receipt](../row_27/centre_beacons.json) gives these cross counts in either direction.

| Target and owner | To 115 at 325 | To 40 at 84 |
|---|---:|---:|
| 45 at 105 | 2 | 4 |
| 47 at 104 | 4 | 2 |

Assume static reciprocal straight travel at common speed one, prompt turns, radar launch at a count boundary, final reception only rounded to \((n-1,n]\) and no missed front. The beacon study resolves its bins for errors at most \(10^{-7}\) per raw mean. Write \(e_i\) for the outward unit ray to face i. For each target draw either axis \(e_{40}\) or \(-e_{115}\) with equal probability. A response linear in the axis thus uses \(u=(e_{40}-e_{115})/2\). This choice needs no measurement of the angle between the axes.

Use twice the lengths in central tick units. At a target let z be its double range, a that of the anchor giving two counts and b that of the other anchor. All three lie in \((3,4]\). The near and far cross lengths in these units are at most \(p=2\sigma\) and at least \(q=3/\sigma\), respectively. For central angles to the target, the cosine rule gives
\[
 \cos\theta_{\rm near}\ge 1-\frac{p^2}{6z},\qquad
 \cos\theta_{\rm far}\le 1-\frac{q^2-(4-z)^2}{8z}.
\]
Indeed \(1-\cos\theta_{\rm near}\le p^2/(2az)\). At fixed z and far cross length q the far cosine increases with b since \(b^2-z^2+q^2>0\). Hence the near cosine is larger and
\[
 |u\cdot e_{\rm target}|\ge \frac{L(z)}{16z},\qquad
 L(z)=q^2-(4-z)^2-4p^2/3.
\]
The sign follows from the table. Both this bound and the sign also hold using \(u/|u|\). For a supplied conversion \(l=1/16\) delay unit per central tick, \(r=lz/2\). The minima of \(L(z)/z\) and \(L(z)/z^3\) on [3,4] occur at endpoints, since subtracting any positive multiple of z or \(z^3\) from L leaves a concave function. This gives
\[
 |u\cdot e|>.03702,\qquad 2.7773 < |u\cdot e|/r^2 <113.778.
\]
Common reflection preserves the dot products. Reversing the two signed commands reverses both predictions.

## 2a · Held position comparison

On the separate Level 4 contact release the manifest SHA-256 is c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Use the centred width 1/80 [pulse](pair_rim.md) at \(N=960\), with independently measured energy \(E=13.8121933\) and blank probability \(c=.87345937\). For a chosen axis draw directions with density \(2|\nu\cdot{\rm axis}|\) relative to uniform, using its sign in the tap parity. The [four-tap prescription](four_taps.md) uses appointments 15/32 and 17/32 with respective signed weights 17/32 and −15/32. The whole range \((3/32,1/8]\) fits the stop menu, including all active bins since \(1/32+13.5/N<3/32\). Supply the timing \(m+r\nu\cdot e\). Keep every trial. At the fourth local write the predicted excess lower frequency at 2996 is
\[
 \Delta=\frac{k c^2 E}{32N^2}\frac{u\cdot e}{r^2}.
\]
The [ordinary calibration](tap_coefficient.md) gives \(k=.00781244314949\) and blank .1180623643. Thus \(7.7530\,10^{-9}<|\Delta|<3.1762\,10^{-7}\). For the [mean-price panel](quiet_price.md) with gain \(1/256\) with blank \(7/64\), the interval is \((3.8765\,10^{-9},1.5881\,10^{-7})\). With other inputs exact, errors below \(1.9\,10^{-9}\) on each loaded and blank frequency would preserve both signs in either test. These are requirements on a future comparison.

**Controls.** Integrating the signed stop probabilities directly in the two [flat timing examples](../row_27/elevation.md) gives the following ordinary shifts with the two-axis draw, in units of \(10^{-8}\).

| Frame | 45 | 47 |
|---|---:|---:|
| Tilted | −3.86884 | 6.74998 |
| Plane with recalibrated bearings | −4.61452 | 6.69171 |

Unobserved delays can reverse both. Retain the five measured azimuths in face order 115,45,47,40,7, assign elevations \(25,-25,25,-25,0\) degrees and double ranges 1.8. Each direct round trip is shorter than its recorded upper endpoint. Nonnegative pair-specific waits therefore suffice for all 15 timing bins at equal rates. The projections change signs. This checks the timing assumptions, without proposing a model of the measured amplitudes.

The source, transfer coefficient and timing bins come from separate readings. Connecting the beacon axes and clock units to the four-tap controls is supplied. A joint test would have to carry the same identified rays and delays into the pulse detector independently of the predicted position probabilities. Programming those delays from a reconstruction would reproduce a [label-dependent response](one_site.md). Neither the registration, a source-dependent flight change nor a gravitational coupling has been observed by this calculation.
