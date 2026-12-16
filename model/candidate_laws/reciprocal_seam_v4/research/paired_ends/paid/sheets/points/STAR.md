# Two calibrated charge readings determine both rates

**2a · D can recover the exchange and the signed electric
coefficient from occupations at writes 2 and 5.** The two
angles require calibrated probabilities, positive exchange
up to π/2 and |4χ| ≤ .1. The [single-coefficient
comparison](../../../../../openwave/row_23/star_lines.md)
allows a common unknown gain and offset with a supplied
exchange. The two instruments make different assumptions.

[Design](STAR_PLAN.md) · [Reader](star.py) ·
[Changed exchange and field controls](test_star.py) ·
[Independent Level 4 calibration](CLOCK.md)

## Which records?

Use the Level 202 radius 3000 follow-up to
`20261203-electric-seams-v1`, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use the [registered four-holder preparations and exterior](../../../../../openwave/row_23/star_lines.json).
G records the two blank parities. On separate copies for each
branch D, holder 1549354381, starts with the lower and records
whether the field at its port reads −3. Count every local
write from release, waits included. Keep the original three
visits GI, DG, GH in order. Take the unmodified field and
the four conditional return rates at each stop with absolute
error 10⁻⁸. These are required accuracies for simulated rates.

## Why two angles?

Use the [sector identities](../../../../../openwave/row_26/blank_capacity.md)
to recover symmetric and alternating probabilities at write 5,

    S = (6r₀₀−r₁₀)/5,    A = 3r₁₁−2r₀₁.

At write 2 all preparations have common home probability p.
Intersect their intervals. Write L = 1−p, x = 4χ and

    ν = √(g²+x²),   a = cos ν − i x sin(ν)/ν,
    L = (g sin(ν)/ν)²,    p = |a|².

The two paths to D at the second stop stay at the leaf
throughout or move to the hub and back. On the active pair
the scalar phase is exp(−i(g+x)), the leaf and hub amplitudes
after removing it are a and its conjugate, and the hopping
amplitude is i√L. In the two intermediate visits a lower
at D pays 2x plus a colour price λ each time, with λ = 0
on S and 2g on A. The hub path must stay at the hub twice.
Removing the common phase exp(−4i(g+x)), the two amplitudes are

    a² exp(2i(g−x−λ)),     −L conjugate(a)².

Thus with B = p²(1+L²) and φ = 2x+4 atan(x tan(ν)/ν),

    S = B − 2Lp² cos(2g−φ),    A = B − 2Lp² cos(2g+φ).

Require .49 < L < .51. Since L ≤ g² this implies g > .7.
Also 0 ≤ sin²g−L ≤ g²x²/3. To see the upper bound integrate
cos(gt)−cos(νt) from zero to one, bounding the integrand by
x²t²/2, then multiply by the sum of the two sinc factors and
g². For 1 ≤ g ≤ π/2 this would put L above .69. Hence g < 1.
This gives ν ≤ √1.01 and |φ| < π/3, so both angles are strictly
between zero and π. Take principal arccosines of (B−S)/(2Lp²)
and (B−A)/(2Lp²). A quarter of their sum is g. Half their
difference in alternating minus symmetric order is φ.
At fixed g the phase increases strictly with x because
tan(ν)/ν is positive and increasing in ν on this domain.
Bisect in x while enclosing g by intervals. Check D2 again
with the recovered coefficients.

| From D2 and D5 | Enclosure |
| --- | ---: |
| Exchange per write | .7853980580 to .7853982688 |
| Electric coefficient per squared field unit per write | .0092592495 to .0092592690 |
| Conditional guide price in radians per T | .2945501186 to .2945501977 |

Both rates agree with the separate pulse at 1950. The third
line applies the [declared eight-pair mapping](CLOCK.md#a-scale-separate-from-the-charged-spectrum)
with equal count units. Fixed inventory makes a uniform
per-stock fee invisible to all these v4 returns. The additional
work and stock-changing instruments are needed on the guide.

## Predict later charge readings

Use the four-location generator on each symmetry sector with
both coefficients inferred. Predict D8 through D68 on the
original lower, both circulation signs and the compensated
upper. For coefficient half widths δg and δχ the change
of each generator has norm at most 2δg+16δχ. Integrating
the unitary difference and telescoping over at most 3n
visits bounds the probability error by 6n times this norm.
Add five input errors for the largest sector contrast and
10⁻¹¹ for numerical evaluation. At n = 23 this is below
.000051. All 168 comparisons pass. They share inputs and
the reversed circulations give equal sector series.

Adding 1/27 at absolute electric reading four leaves the
original calibration intact. On the positive circulation
all 42 comparisons miss. Separate replays vary the exchange
and the electric coefficient together, including zero and
negative fields, and perturb all eight calibration readings.

Run `python -m "$mod.star"` with the [module path](CLOCK.md#reproduce).
