# What if the detector has its own phase?

**Exchanging the detector inputs recovers the price even
with an unknown constant phase and different gains in the
two orders.** This uses the distinction between frequency
and strength in the [opposite-pulse comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/694b792e062b7a5dcadf8bae78c11311fe50637e/model/candidate_laws/reciprocal_seam_v4/openwave/row_23/interband.md).
The [detector](reversal.py) uses the occupied circuit and
the [parked path](PARKING.md). It makes no identification
of the two experimental clocks.

## What survives reversal?

Use the training phase and a single exposure. On separate
copies compare A against B to get the motion coherence C,
and B against the parked arm to get half the reference
coherence F. Turn the second arm by 0, π, π/2 and −π/2.
At each setting read one random matched sum output on the
blank and loaded preparations. Subtract the blank and then
the opposite settings. Combine the two quadratures into
one complex number. Repeat after exchanging the two input
bundles to the same detector.

For coherence Z, the two differences have the form

    U = h exp(−iφ) Z,       V = k exp(−iφ) Z*,

where h,k are positive. Each detector must have one affine
response over its four settings in each order. The experiment
uses offsets .12 and .23, gains .72 and .53, and phases
π/12 for motion and −π/5 for the reference. The inverse
takes none of those numbers. The [algebra](Reading.lean)
gives V U* = h k (Z*)². Therefore

    angle = arg(−(D*)² V U*)/2     for motion,
    w     = arg(−D² V U*)/2        for the parked comparison.

Use the principal half phase. The supply choices have
|w| ≤ 1/12. At the measured q the motion angle is

    atan(m tan(E)/E),       E² = m²+g²|D|².

The selected line has |m| < g. For 0 < E < π/2 the factor
tan(E)/E increases with E since E > sin(E) cos(E).
Thus the displayed angle is strictly increasing in m,
including negative m. At fixed m its dependence on g is
monotone with direction set by the sign of m. The reader
checks the domain at the interval extremes and bisects at
each corner. The sum m+w gives the stationary price.

## Can detector drift imitate an energy?

Use an extra phase π/10 only in the exchanged order.
All eight inferred stationary intervals then lie below
−.08, in conflict with work. Split a fresh copy of the
same donor equally into a bypass with no flight. Its
coherence is positive real. Multiply V U* by the conjugate
of this pilot product to remove the phase difference.
This requires matched phase drift in the pilot and data.
An unmeasured change between them can imitate a price.

| Extra rail on A | On B | Work on both sides | Reversed estimate | With drift and pilot |
| --- | --- | ---: | ---: | ---: |
| No | No | .11720 to .11739 | .11147 to .12300 | .10711 to .12738 |
| No | Yes | .11720 to .11738 | .11134 to .12312 | .10787 to .12753 |
| Yes | No | .20054 to .20072 | .19438 to .20629 | .19030 to .21037 |
| Yes | Yes | .20054 to .20072 | .19512 to .20664 | .19033 to .21006 |

The intervals enclose L and R on their own copies. The
[checks](test_parking.py) also compare the independently
sampled stationary clock on each side.

Use 2³⁶ synthetic trials per marginal. Set ε to
√(log(2048/.01)/(2 · 2³⁶)) plus 10⁻⁸. Fewer than 1024
marginals cover these tests at family risk .01. Each
complex contrast has radius 4√2 ε. For each resolved
contrast the phase error is at most the arcsine of this
radius divided by its measured modulus. Sum half of
the angular errors of both orders and any pilot. Allow
another 10⁻⁶ for unwanted weight and arithmetic. The
detectors sum over all modes and the smallest resolved
contrast exceeds .005. Reject unresolved contrasts,
branch cuts and angles outside the monotone window.
