# What changes when both charges see the same field?

The [two receivers](README.md) can distinguish two
constructions with identical static prices. The first
electric correction predicts the sign of their difference
at all three exchange rates. Treating that correction as
the whole signal misses the calculated interval at each
rate.

[Prediction](SLOPE_PLAN.md) · [Calculation](slope.py) ·
[Full line tests](test_remote.py) · [Scalar reduction](Remote.lean)

## Separate the response from the price of holding the pair

Let Z be +1 at a root and −1 at a tip. The target is
the shared minus separate covariance of the two tip
bits. Multiply all electric writes by t. This defines
a mathematical family for differentiation. Physical
comparisons here use t = 1. Both models have the same
quadratic longitudinal prices. Only the transverse
oscillators differ.

Use the [midpoint coordinates](../joint_price/SPECTRUM.md).
At t = 0 the ground vector is the vacuum times the
uniform position ray. Acting by either Z changes one
exchange price by D = 2g. This line in the scalar sector
is isolated. The linear oscillator forces are bounded
relative to the free generator with arbitrarily small
relative bound, by the annihilation and creation norm
estimates in the spectrum calculation. Thus the resolvent
on a small circle around the ground value has a
convergent Neumann series for sufficiently small |t|.
Integrating around the circle and normalizing the
projected vector gives the local perturbation expansion.
There is no use of convergence at t = 1.

On one shared oscillator of frequency θ the first-order
terms are vᵢZᵢ(b+b†) with vᵢ = −θ αᵢ/2, in terms of
the full displacement αᵢ. The mixed second-order term
is J Z₁Z₂ with J = θ α₁ α₂/2. With separate oscillators
both J and the cross contractions vanish. The common
longitudinal interaction cancels in the difference.

The first-order vector has coefficients −vᵢ/(D+θ) on
the singly flipped one-quantum states. Project the
second-order equation on two flips and zero quanta.
The coefficient there is

    (−J + 2v₁v₂/(D+θ))/(2D).

For the Z product take twice this and add the overlap
of the two singly flipped components, 2v₁v₂/(D+θ)².
The normalization correction multiplies zero. Each
Z mean starts at order t², so subtracting the product
of the means does not affect the coefficient. Divide
by four to convert to tip covariance. Summing the
[reduced terms](Remote.lean) gives

    B = −D/8 Σ θ α₁ α₂ / (D+θ)².

The [tests](test_remote.py) reproduce the coefficient
on explicit small product oscillators without the
projected basis of the full solver.

## Obtain B from one free pulse

Give the lower its sharp write, hold both charges and
measure the [electric response](../pair_source/PULSE.md)
on the dual link through 10,230 free visits. Divide by
the write magnitude three. Orient both readings along
the respective writes. For each eigenfrequency the
average of consecutive readings n−1,n supplies cos(nθ),
weighted by the product of those two unit-link projections.
At n = 0 use the release reading. The needed multiplier
on positive frequencies is

    −Dχj²/8 times f(θ),     f(θ) = θ/(sin θ (D+θ)²).

Use zero at the static response. Every nonzero frequency
is between .05 and 1.24. Extend f evenly, setting it to
zero outside .025 ≤ |θ| ≤ 1.3 within one period.

Take M = 1024, p = 10 and use the normalized
[cosine window](../bearings/CLOCK.md). Let kₙ be the
autocorrelation of the p-fold uniform sum divided by
its central coefficient. Average the translated kernel
against f on 32768 equally spaced nodes. The coefficients
are kₙ times the grid Fourier coefficients of f, counting
both signs at positive lags. The grid exceeds the degree
by more than one, so even at an off-grid frequency θ
the nonnegative weights sum to one. Their means of
sin u and cos u for grid offset u are zero and k₁.

For |u| ≤ .02 the interval stays in one smooth piece at
every tested eigenfrequency. The function sin x/x is
the mean of cos(tx) for t uniform on [0,1]. It exceeds
2/3 on the positive piece, with first two derivative
magnitudes at most 1/2 and 1/3. Differentiating the
reciprocal and (D+x)⁻² gives |f′| ≤ 9 and |f″| ≤ 40
for π/4 ≤ D ≤ π/2. Taylor's estimate gives

    |f(θ+u)−f(θ)−f′(θ) sin u| ≤ 41(1−cos u).

For larger offsets use 16 times the kernel tail
(10,230+1)/(1024 sin(.01))²⁰. Thus the uniform
multiplier error before the price factor is bounded
by 41(1−k₁) plus this tail allowance. The product
weights of the two unit probes have absolute sum
at most one by Cauchy. The [calculation](slope.py)
gives bias below 1.87 × 10⁻⁷ on B and adds at most
.034 ε for uniform reading error ε. The bound concerns
the coefficient alone.

## Compare the predicted coefficient with the full interaction

All entries are multiplied by 10⁶. The rate 3π/16
was reserved after the other two comparisons. Its
coefficient used only the held field response before
evaluating the two coupled ground lines.

| g | Pulse estimate | Pulse bias bound | Full covariance difference |
| --- | ---: | ---: | ---: |
| π/4 | +16.183 | .187 | +15.984 to +16.002 |
| π/8 | −1.717 | .094 | −2.393 to −2.087 |
| 3π/16 | +11.564 | .140 | +11.227 to +11.280 |

The direct oscillator sum gives +16.18296, −1.71684
and +11.56447 in those units. All three are outside
the corresponding full intervals. At half exchange
the seven-step calculation gave −2.602 to −1.877.
Using eight steps tightens the interval and preserves
the discrepancy. A sign reversal is a prediction here.
The higher-order terms cannot be discarded in a
quantitative fit.
