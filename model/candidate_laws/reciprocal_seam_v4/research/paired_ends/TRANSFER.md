# How do the end measurements work?

## 2a · Law and preparation

Use four periodic addresses on each of three axes, two
banks at each address and n internal positions per bank.
Each position has a two-component port. The holders
supply coherent collection, matched phases and clocks,
two calibrated spin labels, a single lower and a
stationary reference with the same lower count. Each
branch is understood to include a matched electric
return to the same exterior. The control with one
extra receiving segment charges the [v4 electric
price](../../dynamics.py) 9/108 per count there.

Let g = π/4 be the v4 neutral exchange gain. Take c = g/2
and a = g/4. Use the three Pauli matrices for the spin
labels and write Q = Σ σⱼ sin kⱼ. Let S be the down shift
on n internal positions. After subtracting a common
price, the [generator](guide.py) is

    H = [ cQ      aT  ]     T = dI − 2S
        [ aT†    −cQ  ]     d = 1 + Σ(1−cos kⱼ)²/2.

Here the spatial and internal operators act on distinct
factors. The sine uses opposite directed paths and each
squared difference reaches at most two steps. The
reference is parked at the common price. We can choose
7c for that price since ‖H‖² ≤ 3c²+81a² < (7c)².
The choice of strengths and simultaneous exposure defines
a comparison law. No transfer from the scheduled v4
release is assumed.

Reversing the internal order while swapping the banks
implements k ↦ −k since reversing S gives S†. The
two labels have identical terminal transfer amplitudes.
At zero pitch let m be the smallest positive price.
For small k the change of T is fourth order. Since the
off-diagonal blocks of H² vanish, the lowest squared
price is m²+c²|k|² up to fourth order at fixed n.
The twofold degeneracy and inverse curvature m/c² do
not establish a physical spin or momentum standard.

L loads the first bank in the profile wⱼ proportional to
2⁻ʲ for 0 ≤ j < n. R collects Jw in the second bank,
where J reverses order. A sequence of balanced paths
with specified attenuation ratios may prepare and undo
these normalized profiles. They are supplied. Choose
the same spin port at both ends and a spatially uniform
input. A uniform link phase selects the block at k
without measuring the other modes. Receivers record a
hit or miss on every attempt.

## Predicting the clock comparison

Write t = 2ⁿ and z for the real signed transfer amplitude
after removing the common phase and a factor −i. At k = 0
the end weight outside the lowest pair is at most

    η = ‖T†w‖² = 3/(4ⁿ−1).

Indeed every entry of T†w cancels except the last.
The [spectral bound](SCALE.md) puts every higher singular
value above one. The lowest left vector is positive.
Its right partner is its reversal with positive sign,
as is seen from the final component of T† acting on it.
Thus the lowest pair contributes (1−ε) sin(mt) to z with
0 ≤ ε ≤ η. The magnitude of the remainder is at most ε
by the reflected profiles. It follows that

    |z−sin(mt)| ≤ 2η,     |z²−sin²(mt)| ≤ 4η.

From the same norm bound mt ≤ ta√η < π/6. The [reader](read.py)
uses R's hit interval widened by 4η, then takes the
inverse sine of its square roots. The second and third
delays use the same error bound. Three times the upper
angle must stay below π/2. For the sign, compare the
collected amplitude coherently with an equal parked
arm and a quarter phase. The two rates (1 ± z)²/4 have
difference z. Other output ports count as misses.

## Where the independent price comes from

On fresh pairs measure one-count transfer probabilities
at neutral gain g and at the near and far strengths a and
2a. For an isolated exchange at strength b on the short
branch the hit rate is sin² b. These calibrate the
individual couplings separately. Denote the measured
ratio near/far by r. For a profile with successive
amplitude ratio r and the same contacts, the mean price
of the positive balanced superposition of the two ends
above the store is

    a r^(n−1) / Σ r^(2j),    0 ≤ j < n.

Only the terminal term of T†w contributes. On the declared
ratio 1/2 the remaining weight ε shifts this mean from
m by at most 6aη since ‖T‖ ≤ 3. Propagate the individual
calibration intervals through the ratio, power and norm
and include this shift. The agreement tests the
specified connection between isolated contacts and the
whole chain. Keeping that connection and the preparation
ratio equated is an assumption. No detector samples
the tiny terminal weight directly.

## What does a push change?

Set one link phase to 1/t with all others zero. With
T held at its rest value, the lowest pair has angle
z₀ = √(x²+y²), where x = mt and y = ct sin(1/t).
Exponentiate H using H². The predicted probability on
the opposite end is

    (x sin(z₀)/z₀)².

For 0 < z₀ < π/2 the amplitude increases with x and
decreases with y. For the first derivative the two
terms are y² sin(z₀)/z₀³ and x² cos(z₀)/z₀². The
second follows from decreasing sin(z₀)/z₀. Use the
clock interval for x and the neutral calibration for y.
The higher modes again cost at most 4η in probability.
Allowing T to change costs at most a/(4t³) more because
d−1 ≤ 1/(8t⁴) and the probability error is bounded by
twice the duration times the norm of the generator change.
The same prediction applies on every axis and either
spin label. A supplied phase resolution of 1/t becomes
a strong apparatus requirement at large n.

## Independent propagation and numerical limits

The [replay](guide.py) uses the full internal spectrum.
For the slow mode take the smaller positive solution
of d−2x = −(2−dx)x^(2n+1). The left column at position
j is xʲ−x^(2n−j). Applying T† gives its reversal times
(2−dx)xⁿ. For the tested settings the fixed-point map
(d+(2−dx)x^(2n+1))/2 maps [1/2,.51] into itself with
derivative magnitude below .001. The remaining columns
are sin((n−j)θ) where

    nθ = kπ + arctan(d sin θ/(2−d cos θ)),    1 ≤ k < n.

Each root lies between kπ/n and (k+1/2)π/n. The arctangent
derivative is (2d cos θ−d²)/(4+d²−4d cos θ), less than
n for these settings. T† gives the reflected column
times (−1)ᵏ √(d²+4−4d cos θ). This exhausts n distinct
directions. Sum the signed transfers on all
columns with the two profile overlaps.

Changing only the last intra-pair sign at rest conjugates
T on its last column. It reverses the final component
of the receiving profile in this calculation. A rephasing
of that detector too would leave no difference. Adding
a receiving field bias shifts every pair's centre by
half the bias and adds its squared half to the squared
oscillation frequency. The common phase drops out of
the hit probability.

The trials use 2³⁸ synthetic draws per marginal, with
simultaneous allowance √(log(2 × 1024/.01)/(2 × 2³⁸))
plus 10⁻¹⁰ for numerical effects. The [tests](test_ends.py)
compare direct exponentiation at n = 8 and 16, exact
integer brackets on the rest line and 150 versus 190
decimal digits on the longest guide. These checks support
the numerical allowance without enclosing every rounding
error. At the longest delays even tiny changes in the
specified rule could alter high-frequency phases. The
analytic tail bound allows any such phases for the
matched comparison.
