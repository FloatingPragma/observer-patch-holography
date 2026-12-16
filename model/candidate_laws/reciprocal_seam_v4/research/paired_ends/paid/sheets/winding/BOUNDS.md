# Which spatial root survives the circuit?

**2a · One double root is visible at the tested distances.**
This bound concerns the five [declared comparisons](__main__.py).
It supplies a spectral premise of the [surface measurement](README.md).
The scalar price and speed inferred from the counts are
checked independently of this bound.

## Counting roots without computing eigenvectors at complex pitch

Divide the generator by T. Let a be the internal coefficient
π/16 or 3π/64, v the magnitude of the normal coefficient,
.318 < v < .354. The transverse coefficient is 1/(2√2).
The spectral offset has magnitude |μ−w|/T ≤ .215/256.
With t the normal pitch and k the two surface pitches, set

    d = 1 + ((1−cos t)² + Σ(1−cos kᵢ)²)/2.
    M = a (dI−2S)J

where J reverses the internal register. The determinant in
the [logarithm](README.md) is, up to a constant,

    det(M² + [v² sin²t + Σ sin²kᵢ/8 − ((μ−w)/T)²] I)².

This follows by squaring the two parities and holds as a
polynomial identity. Its Laurent powers in exp(it) are
bounded by 64 in absolute value. Coefficients are real
and reciprocal. Count roots in |Im t| ≤ .18, with real
part r in [−π,π]. These norm estimates apply to the
generator itself before squaring.

* For .55 ≤ |r| ≤ π−.55 the unshifted real generator has
  smallest singular value at least .318 sin(.55) > .166.
  Going to complex pitch changes either sine or cosine
  by at most sinh(.18). The kinetic change is below .065.
  The internal change is at most
  a sinh(.18)(1+cosh(.18)) < .072. The scalar offset
  is below .001. The sum is below .166.
* Within .55 of π modulo 2π compare first at real pitch
  with d fixed at 3. The singular values are at least a
  since ‖2S‖ ≤ 2. Now |1+cos t| < .164, so |d−3| < .342
  including the one surface pitch of at most π/1024.
  The total change is below .066+.342a < a.
* On the rectangle |r| ≤ .55, |Im t| ≤ .18, deform d
  from 1 to its actual value. Here |1−cos t| < .164,
  so the change is below .0027. With d=1 the internal
  eigenbasis is fixed. The [internal bound](../../../SCALE.md)
  puts every higher singular value above a. Their kinetic
  continuation and scalar offset together cost less than
  .066 relative to the real generator. On the light pair
  the normal sine by itself has singular magnitude at least
  .318 sinh(.18) on the boundary. The combined transverse
  and internal terms have norm below .002. This uses the
  [integer bracket](../../../audit.py) for the lowest
  price .29454 to .29456 per T at full coupling. No zero
  crosses the boundary during the deformation.

For d=1 the light factor has exactly two simple zeros
before the outer square, at opposite imaginary pitches.
The argument principle preserves the count, with multiplicity.
On the imaginary axis put t=iκ. The lowest squared internal
price at κ plus the transverse term, less the squared offset
and the squared normal hyperbolic sine term, changes from
positive to negative between .00053 and .006. In radians
per T the light price lies between .75×.29454 and .29456
at zero. The internal change through .006 is at most

    (Tπ/32)((cosh(.006)−1)²+(1−cos(π/1024))²) < 10⁻⁸.

At the lower endpoint .215² + (.354 T sinh(.00053))²
is below (.75×.29454−10⁻⁸)². At the upper endpoint
(.318 T sinh(.006))² exceeds (.29456+10⁻⁸)² plus
T² sin²(π/1024)/8. These zeros and their multiplicities
exhaust the rectangle. Only exp(−κ) is inside the unit
circle in the strip. Dividing the squared price error
by .318² costs less than 2 × 10⁻⁷ in Y.

## Resolution of the logarithm

The other inside roots have modulus at most exp(−.18).
For all fitted coefficients, including the two-sheet terms
of length 2D±h, the selected length is at least 116. The
other roots contribute at most 62 exp(−.18·116)/(32·116)
before angular aliasing. Sampling at 128 angles folds in
lengths at least 124D away from zero. The light-root tails
on both sides are bounded together by

    2 exp(−.00053·124·116) / (16·124·116 (1−exp(−.00053·128·116)))
    < 4.3 × 10⁻⁹.

The heavier alias tails are smaller than 10⁻¹⁵. The same
bounds cover the negative winding.

Write r for the absolute difference from the log reference
before translating the compact pointer. The symmetric bias
is bounded in magnitude by δ²/(2(r²−δ²)) with δ = 10⁻⁵,
by averaging the two signs inside the logarithm. At most
one normal and internal index approaches within 1/16,
checked on every spectrum. Give it weight 2/(16·116)
and use r ≥ 1/256 there. Use r ≥ 1/16 elsewhere.
The total bias is below 1.7 × 10⁻⁸. The simulation includes
the quadratic term with variance δ²(1/3−2/π²). The higher
terms are bounded by (δ/r)⁴/(4(1−(δ/r)²)) < 1.1 × 10⁻¹¹.
Use 3 × 10⁻⁸ overall, including numerical allowance.
[Direct diagonalization and quadrature](test_winding.py)
check representative pulse signs, pitches and meters in
double precision.

## Count uncertainty

Each binary marginal uses 2⁵² synthetic attempts per angle.
Conditional on the admission counts, the real and imaginary
weights have squared sums 64 each for each tested nonzero
winding. With N the smallest admission count, the joint
complex radius from the two Hoeffding margins is

    log(256) √(2 log(2·65536/.01)/(128 N)).

Add the systematic error. Combining four coherent settings
with absolute weights one half doubles the allowance.
Use interval endpoints throughout and require overlap with
each held measurement. For the five arrays and two banks,
12,800 angle rows use three raw margins each for admission
and the two work contributions. The complex coefficients,
colour readings and stationary checks fit within the remaining
margins at joint 99%. The large counts define a simulation
precision. They are generated as binomial totals.
