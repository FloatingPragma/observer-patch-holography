# Two fields can pass the same light test separately and fail it together

**The sum of the directions and a sign reversal on half of them have identical self-responses. Their cross response is .45123 in a strictly spacelike window, with predicted limit .45114.** They cannot both describe local scalar readings there. This comparison distinguishes two interpretations of the [joint stress](shear_source.md) even before turning on the source.

[Records](angular_locality.json) · [Replay](angular_locality.py) · [Controls](test_angular_locality.py) · [An additional independent mode](sector_copy.md)

## 2a · What the two teams compare

Use the blank [two-pilot probes](screen_return.md) and the [one scalar chart](../row_28/current_field.md). Take the calibrated flat field, dividing out common positive gains. For a unit direction ν compare the original weight 1 with g=+1 when |νₓ|>|νᵧ| and −1 otherwise. On X and Y the sign convention is shared before release. The two teams assemble the signed imaginary part of the ordered correlation using the same initial event, stops and copies. Interchange sweep order with a minus sign where the projected lag reverses. Each lag uses fresh shots of the four terminal comparisons. Sweeps are pairs of local continuing writes.

Use separation R=1/5 along x and clock separation t between R/4 and R/2. Both events can be placed near m=1/2 inside the chart. The separated windows are spacelike in either proposed background. Write q=NR, with N sweeps per unit. Set νₓ=k/q, −q≤k≤q. Use q² equidistant azimuths on each circle with a quarter-grid offset. Average over azimuth. Sum Im W at lag h−k for h=Nt, with half weight at each endpoint of either sum. Multiply each term by the two directional gains. This is the trapezoidal discretization of **8πR** times the time integral of the imaginary part in the field normalization.

| N | Original with itself | Reversed with itself | Cross along x | Cross along y |
|---:|---:|---:|---:|---:|
| 80 | 0 | 0 | .457031 | −.457031 |
| 160 | 0 | 0 | .453125 | −.453125 |
| 320 | 0 | 0 | .451660 | −.451660 |
| 640 | 0 | 0 | .451233 | −.451233 |

Zeros here have numerical residuals below 2×10⁻¹⁵. Along z the cross comparison vanishes. Erasing the phase information removes the signal. The individual X and Y sectors are half the sum and half the difference of these two fields. Each has a nonzero spacelike **self** comparison of opposite sign. These records combine directional measurements at assigned delays. They do not demonstrate a signal physically sent across a spacelike interval.

## 2b · Why the difference survives refinement

For bounded real gains a,b on the same angular channel, let B(u) be the circle mean of ab at ν·e=u about the separation axis e. The imaginary part is

    ⟨ab δ′(t−Rν·e)⟩/(4π) = B′(t/R)/(8πR²)      inside |t|<R.

This follows by differentiating the angular delta integral in t, in the distributional sense. The normalized window therefore gives B(1/2)−B(1/4). For the x cross test, B(u)=(4/π) asin(|u|/√(1−u²))−1 up to |u|=1/√2 and 1 beyond. In the discrete calculation Im W vanishes except for ±1 with opposite signs. The sum telescopes to the same endpoint difference with each endpoint averaged over its two adjacent grid values and itself with weights (1,2,1)/4. Two azimuth intervals give a conservative endpoint-difference error of 8/q². This estimate covers angular discretization alone. The three-point error also tends to zero as q⁻² on these smooth subintervals. An interior smooth window with nonzero pairing against B′ works as well.

For locality with the original field on an open patch, the cross comparison must vanish for all strictly spacelike separations. Then every such circle mean of g is constant almost everywhere in u, equal to the global mean. Consequently g minus its mean integrates to zero against every power of ν·e for every axis. Polarization and density of polynomials on the sphere force g to be constant almost everywhere. Equivalently one may use almost every axis and continuity of these moments. For several real gains, every product must be constant. Their Gram matrix has rank at most one on a single angular channel.

This argument assumes the common delay dictionary and fixed limiting gains with convergent weighted angular measures. Changing the sign convention everywhere changes the field convention everywhere. It gives no distinct local carrier. **An extra copy or a sign pattern alternating ever faster on refinement is different.** The [copy control](sector_copy.md) tests that possibility on the same smooth drives. Derivative couplings, different event assignments and nonlocal detectors lie outside the gain test. Locality of the physical events and universality of the stress still need independent evidence.
