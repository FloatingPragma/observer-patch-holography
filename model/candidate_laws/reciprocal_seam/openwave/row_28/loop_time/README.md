# Which changes of aperture could give exact round waists?

**Only four pairs survive. No three distinct durations on one fixed-rate
record clock can all have exact round de Sitter waists made of complete
Level 202 faces.** This holds for any choice of the faces, any common
time per tick and even subdivisions into halves. At the scale of one
hexagon the curvature signal is far below a corner. The restriction
concerns an exact identification. Smooth areas inferred from noisy or
weighted measurements need a separate calibration.

[Fractional measurements](masks/README.md) can evade this exact grid condition. A second response or a variance comparison distinguishes two preparations with identical means.

[Design](DESIGN.md) · [Receipt](record.json) · [Replay](check.py) ·
[Controls](test_check.py) · [Algebra in Lean](Clock.lean)

## The proposed comparison

Observer 0 commissions a challenge and records a matched reply after
a positive number of ticks on its own clock. For each duration T, grant
an independently identified round waist between those events. Grant
the same positive proper time per tick and a common area per corner.
The [registered face chart](../../../SPEC.md#declared-construction)
gives total weight W = 10 × 4²⁰² and M = 6W = 15 × 2⁴⁰⁶ corners.
The [loop reading](../operational_endpoint/README.md) for an oriented
patch of weight p gives J/p = 1−p/W. For the proposed identification
of the whole chart with the physical horizon and the patch with
a proper waist, [the diamond law](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L270)
requires

    s(T) = p/W = 1−J/p = tanh²(cT/(2R)),

with R the same horizon radius. This is a comparison between changes
in aperture and elapsed time. It also needs the side of the aperture
since a patch and its complement have equal J.

The commissioned [Level 202 replies](../waist_test/README.md)
on the certified dependencies of observer 0 include every even duration
from 2 to 16 pulses. The [independent replay](../clocked-waist-ambiguity.json)
agrees on the source journal and all 84 responses. For release
`20261203-electric-seams-v1`, the radius-3,000 manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Only six of the 28 pairs of durations permit any shares in the table.
No three can work together. No assumption that reply counts measure
area enters the test. These are commissioned clocks and conditional
replies. Their proper timing and the identification of any physical
waist are open.

| Later / earlier duration | First share | Later share |
|---:|---:|---:|
| 2 | 1/15 | 15/64 |
| 2 | 1/3 | 3/4 |
| 2 | 3/5 | 15/16 |
| 3 | 1/5 | 4/5 |

Each row exactly satisfies the two time equations for a suitable
clock gain and fits the corner grid. The table makes no claim that
any particular enrolled chart has a connected patch of that weight.

## Why the list is complete

**Reduce the times.** Write the elapsed durations as j and k times
one common interval with j < k coprime. Put x equal to that interval
in units 2R/c and write Fₙ(s) = tanh²(nx) for s = tanh²x.
The two measured shares Fⱼ and Fₖ are rational. Then s is rational too.
Indeed zₙ = exp(2nx) = (1+√Fₙ)/(1−√Fₙ) is rational or quadratic with
conjugate 1/zₙ. Every positive power of a quadratic zₙ is still
irrational since zₙ > 1. Thus zⱼᵏ = zₖʲ puts both in the rationals or
the same quadratic field. Bézout gives z₁ as a product of integer
powers of the two. In the quadratic case conjugation inverts z₁, so
s = ((z₁−1)/(z₁+1))² is rational in either case.

**Denominators.** Reduce s to m/d with 0 < m < d. For odd n write

    (√d + √m)ⁿ = √d Bₙ + √m Aₙ,    Fₙ = m Aₙ²/(d Bₙ²).

For even n write

    (√d + √m)ⁿ = Bₙ + √(dm) Aₙ,    Fₙ = dm Aₙ²/Bₙ².

Here the integers Bₙ and Aₙ collect even and odd binomial terms
respectively. Bₙ is coprime to m and for even n also to d. At odd n
Aₙ is coprime to d. A common odd prime divisor of Aₙ and Bₙ would
divide (d−m)ⁿ by multiplying the expansion by the one with opposite
sign. But then Bₙ is congruent to 2ⁿ⁻¹ d^⌊n/2⌋ modulo that prime,
which is nonzero. Thus every odd prime in Bₙ would contribute at
least its square to the reduced denominator. All shares here have
denominator dividing M times a power of two, so **Bₙ must be a power
of two**. For odd n the odd part of d must also divide 15.

**Odd multipliers n ≥ 3.** If just one of m,d is even, Bₙ is odd
and greater than one. Both must therefore be odd, with d in {3,5,15}.
The binomial sums obey

    B₁ = 1,   B₃ = d+3m,
    Bₙ₊₄ = 2(d+m)Bₙ₊₂ − (d−m)²Bₙ.

If d−m is 2 modulo 4, the exponent of two in Bₙ is exactly (n−1)/2
by induction. The second term has this predicted exponent at n+4,
the first has more. Yet Bₙ ≥ d^((n−1)/2) > 2^((n−1)/2).
Otherwise put Cₙ = Bₙ/2ⁿ⁻¹. The recurrence now has coefficients
(d+m)/2 and −((d−m)/4)² with C₁=1, C₃=m+(d−m)/4. If 8 divides
d−m these integers stay odd. Otherwise the parities repeat 1,0,1
and only multiples of 3 can be even. Here d≥5 implies Cₙ>1, so
a power of two requires 3 dividing n.

For odd multiples of three, B₃ divides Bₙ by factoring the odd power
sum of (√d±√m)³. The quotient is integral since the sum and product
of their squares and the product of the two cubes are integers, and
the quotient is symmetric of even degree. Checking d in {3,5,15}
and the odd coprime m below it gives only m/d=1/5 with d−m divisible
by 4 and B₃ a power of two. Then F₃=4/5. Any larger odd multiple
applies an odd multiplier ≥3 to 4/5, already excluded by mixed parity.

**Even multipliers.** No rational base gives an allowed F₄. Its
B₄ = (d−m)²+8dm exceeds 8 and is never divisible by 16, as checked
by [residues](Clock.lean). This excludes every multiple of four by
composition. At n=2r with r odd and ≥3, Fᵣ(F₂(s)) would require
F₂(s)=1/5 by the odd case. This is impossible since
1−F₂(s)=((d−m)/(d+m))² and 4/5 is no rational square.

Only indices 1, 2, 3 remain. Index 3 requires s=1/5, for which
F₂=5/9 is off the grid. For indices 1 and 2, d divides M up to
a power of two and m+d must be a power of two. Both m,d are odd.
The same short enumeration gives the three doubling rows. Products
of any two allowed ratios exceed three, which rules out three times.

## Resolution and controls

For n corners at T the predicted shortfall from the flat prediction
of 4n corners at 2T is

    4n − M F₂(n/M) = 4n²(2M+n)/(M+n)².

This increases strictly for n>0, since n/(M+n) and 2M+n increase.
One hexagon gives **1.162 × 10⁻¹²¹ corners**. The first one-corner
difference requires **1.7603 × 10⁶¹ corners** at T. This comparison
holds the first area and time ratio exact. It gives no protection
against those calibration errors. A test at smaller scales needs
independently calibrated fractional areas or a theorem for their response.

The [tests](test_check.py) use binomial sums independently of the
addition-law replay and recover all four rows on reduced bases of
denominator at most 38 and indices through 18. Changing the grid to
9M admits 1/3, 3/4 and 25/27 at three successive durations. The
odd-square condition matters. Lean checks the residue calculation,
three-time contradiction given the ratio list, and deficit identity.
The general integer classification is proved above.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/loop_time
python3 -B "$d/check.py" | diff - "$d/record.json"
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.loop_time.test_check
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Clock.lean")
~~~
