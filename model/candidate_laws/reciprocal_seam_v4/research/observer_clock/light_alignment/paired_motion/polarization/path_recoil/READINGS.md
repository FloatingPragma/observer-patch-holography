# How do the observers measure the moving charge?

[Reconstruction and results](README.md) · [Doubled stops](recoil.py) ·
[Neutral prediction](comparison.py) · [Full experiment](experiment.py)

## 2a · A single extra lower on two moving modes

Use the [signed path counter](RULER.md). Each home selects
the lowest two singular modes by a coherent sorter. Within
the two selected planes use the polar projections of the
resting tag columns as frames. Their phases are shared with
the neutral comparison. The transfer M from A to B has
both singular values s. In a singular basis the two forks
give the same single-occupation matrix

    h = [ −m   s ]
        [  s   m ],     E² = m²+s².

This is the [balanced generator](../fixed_fork/TREE.md)
with the ground of every other fork filled. Each selected
fork starts on A. On the loaded preparation also fill one
of the B seats, with equal probability. Count how often
both B seats end full. The full fork cannot move. The
other fork transfers with probability p(t) = b², where

    c = cos(tE),   b = s sin(tE)/E,   z = m sin(tE)/E.

In the blank preparation ask for a uniformly chosen B seat.
This gives the same p(t). The mean number of occupied B
seats changes from 2p to 1+p. Thus the extra occupation on
A is p and the one on B is 1−p. All trials count. The
transition also occurs on the blank, so it alone would
not price an individual delivered lower.

Start with stops 1, 2, 4, 8, 16, 32, 64. Use

    p(2t) = 4p(t) cos²(tE).

The one-count phase ceiling 1.2 follows from the port
bound W = 3π/8 and an arm magnitude at most 9/108.
The [inverse](recoil.py) checks t times the preceding
upper bound is below π/2 before each division. The two
stops give an interval for cos(tE) on its positive branch.
Intersect the resulting frequency intervals. Reject an
unresolved denominator, an alias or disjoint intervals.

For the sign, stop at 32 and apply +i or −i to B before
a second 32 counts. The first output on A,B is (c+iz,−ib).
The continuations give p± = 2p(c±z)². Hence the sign of
p+ − p− is the sign of m. Recover

    s/E = √p / sin(32E),    |m| = E √(1−(s/E)²).

Only the loaded frequencies enter. On a single fork the
quarter phase changes the mean exchange energy by
2mp ± s√p(64). Its immediate terminal work is zero.
The program verifies these amounts against the two changes
of the full generator expectation. Double them on the
blank. A subsequent free interval adds zero mean work.

## How can this disagree with a scale?

The [store test](../fixed_fork/DETECTOR.md) measures the
charge and hole individually. For a common trunk mismatch
δ and a relative voltage u the two standing costs are
m+δ+u and m+δ−u. Both must agree with the moving bias
before it prices either charge. Even with this agreement
a voltage on every conserved lower including the store is
unobservable. Holding the exchange fixed and reducing
the trunk by one link gives δ = −9/108. The standing
costs fall to −6/108 while the moving rail probabilities
stay unchanged. The control keeps the prepared inventory
even though the shortened bank is unstable to redistribution.

For a separate energy comparison leave the negative modes
filled and put one extra lower in a positive mode or in
the zero-price store, with the same total inventory.
The relative phase of the two arms is exp(−itE). Read
the quadrature (1+sin(tE))/2. The replay evolves the
singly occupied ground and the doubly occupied fork with
their respective full blocks, retaining the relative
phase. The two arms have matching preparation and
analysis controls.

For the three-axis comparison the terminal field gains
.02767190 and the off-diagonal exchange gains .00021216
on adding the lower. The trunk gains 1.25, cancelling the
change of −1.25 in the diagonal exchange. The sum is
.02788406 per matched count in phase units. These terms
follow by taking the two occupations and the exchange
expectation in the lower single mode and subtracting them
from the full fork. The store pays zero. A reversible
external transfer must supply the difference. With the
two selected forks reset to A, their mean preparation
costs above their respective minima are 2(E−m) on the
blank and E−m on the loaded bank. The additional cost
on that reset bank is m. The [whole-bank comparison](EXCHANGE.md)
also accounts for the change in all spectator modes.

### Can independent clocks detect an opposite price shift?

After both forecasts use fresh arms on the full and empty
fork. Compare each to the singly occupied ground against
the same zero-price store. Read the sine quadrature after
one count and 23 counts. Assume a signed price within
±1.2 on these balanced banks, including the voltage control.
This follows from the port and arm bounds even after adding
1/108 to the array price per lower. Invert the first sine
on its principal branch and require that multiplying this
interval by 23 stays inside (−π/2,π/2). Intersect with the
longer reading. This extra stop removes the aliases that
23 and 46 alone would leave.

For the positive addition and vacancy costs A and H write
L = (A+H)/2 and u = (A−H)/2. On the specified model,
the mismatch is L−√(m²+s²). At both held settings and
homes its magnitude is bounded by .00000308. The separate
voltage magnitude is bounded by .00000056. The control
adding a relative 1/108 gives u between .0092586 and
.0092600, with the same average price. Thus averaging
alone could hide that change.

With the fork balance assumed, use √(L²−s²) to infer the
rest bias without the X and Y charge calibration. On the
three-axis setting this gives .0277772 to .0277782 at
observer 0 and .0277774 to .0277784 at home 1597151106.
The neutral calibration is shared with the forecast. This
check does not improve the original forecast retroactively.

## Can a neutral probe predict a signed charged reading?

Use an uncharged upper with the same transfer M, zero
bias and otherwise vacant seats. The neutral rail counts
through T = 64 give s by the same doubled-stop check and
then asin(√p(T))/T after checking Ts < π/2. Supply this
neutral coupling and the common phase reference. On the
charged bank the two original A seats and all high
negative modes are occupied in both trials. The neutral
and charged additions each use an equal mixture on B.

Let S be the resting pair on each rail. For χ equal to
(1,i)/√2 or (1,0) use the four single-seat questions

    (Sχ on A, λ Sχ on B)/√2,      λ = 1, −1, −i, i.

Each probability is the occupied weight on that seat.
Subtract the blank for each setting. Combine the first
difference of these excesses as the real part and the
second as the imaginary part. This gives a complex
number Z. The subtraction cancels every common occupied
column, even as the reset A seats change during the pulse.

In the polar frames let A and B be the embeddings of
the low planes and R = M/s. The excess is the projection
on the two propagated B columns divided by two. With
g = sin(tE)/E their A and B components are −isg A R†
and (cos(tE)−img)B. Consequently

    Z = −i s g (cos(tE)+i m g) χ† S† A R† B† S χ.

The neutral transfer has the same last factor, of modulus
at most one. Divide the charged coefficient by the neutral
one, −i sin(Ts)cos(Ts), to predict Z from the neutral
readings alone and the two inferred intervals. The
charged detector receives the original constant S on
both rails, including their overlap losses. The comparison
also predicts the total transfer and the parked charge.

Replace each directional effect by its opposite without
changing the real steps, reflections, phase rule or weights.
Reversal of each attempted step takes Q(k) to Q(k)†
under this replacement. All singular values coincide.
The two polar frames interchange. The charged signal
distinguishes the alternatives at fixed phase and tag
conventions. A simultaneous relabelling of the reference
is outside that inference.

## Precision of the comparison

Each count uses N = 2³⁸. With risk α = .0001 the frequency
radius ε is √(log(2/α)/(2N)) plus 10⁻¹⁰ for numerical
comparisons. For the ratio inversion bound the square root
of a frequency by √(log(2/α)/N) plus 10⁻¹⁰. Indeed the
binomial Chernoff exponent per trial at q is at least
−2 log(√(pq)+√((1−p)(1−q))) by Jensen, hence at least
(√p−√q)². Apply both tails. Carry the endpoints through
the monotone divisions and square roots. The numerical
allowances are working tolerances without interval
certification of the linear algebra.

For estimated half widths dm and ds take D = √(dm²+ds²).
Both the energy change and generator norm change are at
most D. The integrated difference of the two unitaries
has norm at most tD. This bounds the change in a binary
probability by tD on a single input. The parked probability
uses tD/2. Allow another ε for each sampled comparison.
For Z the two amplitude factors contribute at most 2tD.
The neutral denominator changes by at most T ds. If G
is the complex gain at the interval centres, the comparison
radius is

    2tD + |G|(T ds + 2√2 ε) + 4√2 ε.

The last two count terms allow two differences for the
empty neutral bank and four for the charged bank, in each
quadrature. Bound joint risk by summing across the two
homes. Each uses 46 training bounds, 108 per forecast
setting including the extra clocks, 18 store bounds and
39 in the exchange and rotation comparison. The sum is
at most .0638, including
both kinds of bounds on the same counts. These sampling
bounds concern repeated simulations on the specified bank.
They exclude errors in preparing its modes or converting
to physical units.
