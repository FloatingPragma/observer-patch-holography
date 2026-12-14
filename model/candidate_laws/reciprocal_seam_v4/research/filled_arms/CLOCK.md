# Does the phase gap measure the work of a promotion?

**The two readings differ on the disjoint release.** Holder 4 infers
a gap of .0250086 radians per matched count from arrivals. The ten holders
price the corresponding change in their first two live work banks at
.0196410 in the same phase units. Returning to the first contacts costs
another .0039280 in the promotion comparison. These differences exclude
using the phase alone as the rest energy on this preparation.

## What is compared?

Use [five tracks](PREPARATION.md), the ordinary [v4 release](../../dynamics.py)
on each and the declared link priority. Every track runs along the entire
path. Contacts start at 0, 2, 4, 6, 8 on the first count and at 1, 3, 5, 7
on the second. Repeat these two matchings. The link 4–5 participates and
there is no extra end price. Holders 0 through 9 count their own continuing
records after the matched release, including waits. They compare the same
identified counts. There is no conversion to seconds.

Each preparation uses a common coherent port rotation on all five
tracks. The rotation includes the electric records. The occupied columns
can be completed to a unitary and implemented by the adjacent rotations
of the [arm device](arms.py). The apparatus supplies those operations
and their phase reference. For a sharp order the mean load after a
common operation is the sum of the five single-input probabilities.
Every superposition of orders has this same mean since changing one
track alone cannot connect two distinct orders. This argument applies
to any additive work reading too.

The full distribution distinguishes preparations. At holder 4 after
two counts the mean is .499999998 on both odd launches. The sharp order
gives probability .0625000 of a double arrival. The filtered order
gives less than 10⁻²⁵ in the numerical replay. The ideal alternating
order gives zero. The [full test](test_bulk.py) retains loads zero
through five.

## Infer the clock from motion

Write d = +1/72 for tie bit 1 and −1/72 for bit 0. This is half the
even minus odd electric price. Put w = √(g²+d²), a = g sin(w)/w,
b = d sin(w)/w, c = cos(w) and p = a². In each cell (2j,2j+1) the
first gate after removing a common phase is cI + iaX − ibZ with Pauli
matrices X and Z. On a pattern whose next cell has phase factor exp(ik),
the second gate has the same diagonal and multiplies its upper and lower
off-diagonal entries by exp(−ik) and exp(ik). The product has determinant
one and half trace

    cos Ω(k) = 1 − 2b² − p(1 + cos k).

At k = π the two phases are ±Ω(π) in two counts. Their separation
per count on the branch near zero is Ω(π) = 2 asin |b|. This is a
local propagation identity. The two terminal holders violate the
pattern after a period. No global standing wave is assumed.

In the [first comparison](bulk.py), occupy all odd ports. In another
bank move the normalized odd pattern at pitch k to holder 8, keeping
the other four occupied directions. At count four only inputs 0
through 7 can contribute to holder 4. At count two the set is 2 through
5. The spare contributes zero in both cases. Five times the drop in
mean load therefore gives the intensity from a unit pattern over the
entire contributing region. Multiplying the two gates gives

    P₂(k) = 4p [c cos(k/2) + b sin(k/2)]²,
    P₄(k) = 4 P₂(k) cos² Ω(k).

The second identity follows by squaring the two-count product and
using its trace. Take positive square roots at π/2 and 2π/3, where
the declared single-edge range gives 0 < Ω < π/2. If the measured
cosines are x and y, then p = 2(y−x) and cos Ω(π) = 2y−x.
Both absolute strengths must accept the same sign of b. Reversing the
priority gives a positive intercept from the ratios alone and fails
this strength test. Dropping the electric price or exchange, or adding
a linear tilt of 1/108 per address, also fails the [two readers](test_bulk.py).

At allowance 10⁻¹⁰ per computed mean and bit 1, the inferred gap is
.02500839 to .02500881. The withheld alternating pitch gives
.000312678 and .001249929, within both predicted ranges. The opposite
tie bit reverses the signed comparison and preserves the gap.

## A single arrival bank for each pitch

The [second reader](screen.py) puts four spectators at 0, 1, 7 and 9.
One input starts at 5 for a one-count measurement of p. For two
counts split it equally over 3 and 5, with relative phase k. The
spectators cannot reach 4. Every trial is binary regardless of order.
At k = 0, π/2, −π/2 and π the probabilities are respectively

    z = 2pc²,    x = p(c+b)²,    y = p(c−b)²,    r = 2pb².

Predict the withheld r from (x−y)²/(4z) and recover b² = r/(2p).
Check x+y = 2p(1−p) = z+r and the direction from x−y. The
[Lean identities](Reading.lean) check both eliminations under their
stated equations.

For bit 1, seed 311 and 8,388,608 independent simulated binary trials
per bank, the first four hit counts are 4,192,867, 4,193,465, 2,169,594
and 2,023,435. The inferred gap lies between .02331 and .02599.
The predicted arrival interval is .0001360 to .0001686. The withheld
bank gives 1,303 hits and an interval .0001423 to .0001691. The
reader uses exact binomial tails .001 on each side per bank plus
10⁻¹⁰ numerical allowance. The union bound gives at least 99% joint
coverage for the five banks on that bit. These are counts sampled
from the computed probabilities given preparation success. They
exclude uncertainty in the apparatus settings and the cost of retries.

## Check the live work separately

Use the fitted magnitudes with a,c positive. Set tan(2φ) = a/c on
0 < φ < π/4. The two alternating patterns at π have cell vectors
(cos φ, −i sin φ) and (−i sin φ, cos φ). Direct multiplication gives
opposite eigenvalues of (cZ−aY)/√(1−b²), where Y is the Pauli matrix.
The two-count product in the interior is

    (1−2b²)I − 2ib(cZ−aY).

Compare the patterns with the same four spectators at the other
orthogonal odd pitches π + 2πj/5 for j = 1 through 4. On separate
copies read every link square and active exchange sign. Apply
[v4 work prices](../../CELL.md) and divide by six to report phase
units. The spectators cancel. The first active pairs have zero real
cross term on either signal. One count reverses the sign of the Y
component and keeps the Z component. The second active pairs also
have zero real cross term and equal total loads in the two arms of
the comparison. The field difference at either matching is therefore

    Δ = 2d c / √(1−b²).

For this w between .78 and .79, sin(w)/w > .89, c < .72 and
√(1−b²) > .99. Hence 2 asin |b| ≥ 2|b| > |Δ|. The discrepancy
persists even with exact preparation. The [work calculation](bulk.py)
also records both absolute bills on return to the first matching.
Within a fixed matching its generator conserves its mean. The change
of the total bill at a switch thus prices that switch. The first
switch cancels in the difference. At the return, the two idle ends
have acquired different phases from the interior and the exchange
difference is +.0039280 for bit 1. Bit 0 reverses the work differences.

The gap in the [simultaneous device](README.md) concerns a different
release. This calculation rules out identifying the disjoint clock
gap with either live promotion bill. The physical clock, free charged
species, spatial spin and cost of preparing or detecting the signal
are undetermined.
