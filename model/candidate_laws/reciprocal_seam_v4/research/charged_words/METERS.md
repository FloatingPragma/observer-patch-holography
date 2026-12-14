# How do the receivers separate work from an arrival frequency?

## One opening, two prices

The four [opening records](../internal_charge/tree.py) have
probability 1/4 each. A whole exchange when needed leaves
the lower at A and the upper at the other holder. Two
binary trees each have 120 retained leaves at depth seven.
A is one step above either root. Extend each leaf by one
edge. A lower at a near or far seat adds −3 in thirds on
the inward cut of the occupied tree, +3 on the reversed
copy. At the final edge only the far seat gives this change.
The [survey](source.py) checks all seats and both stores.
Extra approach edges increase both bills equally.

An endpoint transposition follows a path of whole exchanges
and reverses all but its last edge. This restores every
intermediate label. The tree and fixed exterior determine
the links from the final labels by stripping leaves. On the
ordinary preparation the electric bills in phase units are
9/12 and 8/12. Write D for their mean and h for half the
difference. Using the far input first, the [native](../../dynamics.py)
charged and neutral generators, including the held approach,
are

    Hₑ = (D+g)I + hZ − gX,     Hₙ = g(I−X),     g = π/4.

The guide uses both. In storage the charged endpoint is held
and the neutral contact has odd sign. After one interval swap
the stored lower, wait one more interval and return it by
another full swap. At either starting seat B reports average
price C = D+2g. The booked link changes are −1/12 and +1/12
in one order or the reverse. The field returns exactly.
A coherent comparison requires the controller to close
without keeping an arm label. Pulse costs outside these
link changes and the cost of preparing the apparatus are
unspecified.

Set w² = g²+h². The four prices of the released guide
relative to C are ±(w−g) and ±(w+g). The selected stationary
input has the positive eigenvalue of hZ−gX and even neutral
sign. The difference d = w−g is also the light line of the
[moving model](SPIN.md). It is **not the ground energy of one
isolated charge**. The same charge and neutral sign admit
the lower price −(w+g) relative to C.

## Count terminal arrivals

On each edge launch on one end and read its opposite on
independent copies. The [clock](clock.py) gives
P(t) = A sin²(tw), where the frequency and strength are
unknown to the reader. Two stops determine the strength,

    A = 4 P(1)² / (4 P(1)−P(2)).

Use interval bounds before division. Intersect both arcs
of sin² and every translate at powers of two through 4096
and their successors, retaining all frequencies in [0,π/2].
The generator bound puts both frequencies in this range
on the fields tested. Reject unresolved branches. The
difference uses separate neutral and charged reports.
The reader needs neither the nominal gain nor the electric
bill to recover these two frequencies.

For the lower at incoming background f, the outward
fields on the two seats are f−3 and f. Thus

    w(f)² = g² + (3−2f)² / 72².

Fit only the affine dependence on (3−2f)². With a and b
the squared readings at zero and one, the balanced
intercept is (9b−a)/8 and the prediction at −1 is 3a−2b.
Subtract the shared neutral frequency after taking square
roots. This tests the dependence without calibrating a
charge energy from the third field. The balanced intercept
agrees with g². A colour at background 4 has endpoint
squares 25 and 16 instead of 9 and 0. Its entire isolated
generator differs by 16 I/108. A cut or comparison with
an independently priced arm distinguishes the two cases.

## Weigh the same charge

A first-count arrival p and the exchange-even probability
x on separate copies satisfy h/g = (1/2−x)/p by exponentiating
the charged two-by-two matrix. Set r to this measured ratio,
2α = atan2(1,r), and prepare (cos α, −sin α) with the upper
even. The [work reader](scale.py) then uses fresh measurements.
Let z be the far probability, a the charged even probability,
n the neutral odd probability and b the stored neutral even
probability. The difference of mean prices is

    h(2z−1) + 2g(n+b−a).

The field survey fixes h. A fresh neutral arrival fixes g
on its first quarter period. The generator audit divides
the v4 work convention by six to report phase per interval.
The far and near comparisons individually give −.04056220
and +.04277113 for the counted preparation. Their mean
is .001104465. Choosing one stationary store would change
the answer.

For true ratio q the squared sine of the error between the
prepared and target axes is

    L = (q−r)² / ((1+q²)(1+r²)).

Both ratios are positive. Take the larger endpoint value
on the calibration interval. This bounds the probability
of leaving the prepared ray at any count, here below
1.13 × 10⁻⁷. The energy width is at most w√L. The correction
from the measured mean to the stationary value lies
between zero and wL/(1+√(1−L)). The upper is prepared in
an exact sign eigenstate. The count bounds include checks
of this assumption on guide and reference copies.

## Close the reference against a turn

The [interferometer](echo.py) compares both arms after
an even number t of matched intervals. Undo the input
splitters and retain every output. Use the charged odd
input and then the far input. The complex overlaps from
the four quadratures are respectively

    zⱼ = exp(igt) [cos(wt) − i cⱼ sin(wt)],   c = (g,h)/w.

For multiples of four their real parts are cos(td) and
the two negative imaginary parts form c sin(td).
At count two the negative imaginary parts give sin(td)
and the real parts form c cos(td). This step uses the
exact neutral release phase. The length and the first
component's sign recover the missing quadrature without
entering the tilt. Unwrap the phase from [−π/2,π/2]
using successive doublings. Reject multiple continuations.

Repeat with the two orders of orthogonal spatial half
turns against each other on the same travelling charge.
The [prepared address](SPIN.md) is exactly odd under
their difference. Every sum probability complements its
ordinary reading. A copied arm label loses all contrast.
Holding the store fixed fails the common quadrature test.

## Counting assumptions

Each family uses independent simulated draws. The clock
uses two million trials per probability, seed 541. The
field test uses seeds 569 to 571 and divides its .01 risk
across the three clocks. The work meter uses 100 million
per flag, seed 547. For both use two-sided exact binomial
bounds and a union bound over the flags, including both
calibration flags and the five fresh work flags.

The turn test uses two million accepted preparations per
probability, seed 557. For M probabilities use error
e = √(log(2M/.01)/(2N)) + 10⁻¹⁰ for N trials each.
Each quadrature difference costs 2e. The combined complex
error radius is 2√3 e. When the sign is unresolved set the
split component to zero and add its measured length to
the radius. For complex estimate z and radius R below
its magnitude the angular error is at most arcsin(R/|z|).
The numerical allowance 10⁻¹⁰ is a tolerance in each
family. Counting coverage presumes ideal bookings and
clock matching.
