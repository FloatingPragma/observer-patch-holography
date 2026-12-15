# How much could a lower line carry?

**On each of the four local recordings the weight from
.39170 to .39370 is between .01417 and .01566. The entire
arc from zero to .35 carries less than .000061.**
These are unnormalized weights per attempt. They apply to
every positive distribution consistent with the [local
moments](CLOCK.md) and their simultaneous error bound. A
continuum is allowed. The calculation does not assume ten
lines. It permits a faint lower component.

The [reader](windows.py) follows the positive-moment approach of
[the v4 join comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/e76e8b757827d1b1c690e3661484c22cc9d787a3/model/candidate_laws/reciprocal_seam_v4/openwave/row_23/join_lines.md)
on the separate local data. The centre c = .39270 was
chosen after reading those data. Use the same signed
convention for withdrawal as in the clock experiment.
Only prices modulo a full turn are tested.

## From returns to window weights

For a positive measure μ let zₜ be the integral of
exp(−itE) against μ. For any real trigonometric polynomial
of degree at most 383 with these exponential coefficients
wₜ, sum wₜ zₜ including negative indices by conjugation.
This gives the integral of the polynomial. Bound its error
by the sum of |Re wₜ| + |Im wₜ| times twice the marginal
error at every index. The same count bounds hold for all
these windows, including windows chosen after the experiment.

Put x = E−c reduced to [−π,π] and let Aₙ(x) be the mean
of exp(−itx) for t = 0 through n−1. Use

    K = |A₆₄(x)|⁴,
    D = K (1 − mean cos(tx) for t = 130 through 257).

The two degrees are 126 and 383. Convolution of identical
uniform boxes, centred at zero delay, gives the coefficients
of K. Shifting by c supplies the phases. Both tests are
nonnegative.

For |x| ≤ r = .001, K is at least
[sin(32r)/(64 sin(r/2))]⁴ by monotonicity on the first
lobe. Divide the upper K integral by this minimum for an
upper weight. To bound the weight from below, use K ≤ 1
and D ≥ bK outside this arc. Subtract the upper integral
of D divided by b from the lower integral of K.

Take b as the least of the following three numbers.

* For r ≤ |x| ≤ π/257 every cosine is decreasing with
  |x|, so use the mean of 1−cos(tr).
* From π/257 to 2π/128 bound the magnitude of the mean
  exponential by sin(64π/257)/(128 sin(π/514)). Subtract
  this bound from one. The normalized sine ratio decreases
  up to its first zero because u cot u decreases on (0,π).
* Above 2π/128 the magnitude is at most 1/(128 sin(π/128)),
  below one half. Use b = 1/2 for this part.

## An independent limit near zero

Sum |A₁₂₈(E−2πj/384)|⁶ for j from 0 through 21.
The degree is 381. Every E between zero and .35 is
within π/384 of a centre. Its nearest term alone is
at least [sin(π/6)/(128 sin(π/768))]⁶. Divide the
upper integral by this minimum. Combine the polynomial
coefficients before charging the moment errors.

These bounds require a common positive spectral measure
within the allowance for preparation and numerical errors.
They constrain weight coupled to the source. They leave
unseen modes and the interval between the two tested
windows unconstrained by this comparison.
