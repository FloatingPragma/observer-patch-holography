# One bright transition, without a lowest-line filter

[Birth and price records](records.json) · [Control and readout](README.md) · [Algebra in Lean](Birth.lean)

## The undriven comparison

Use the vacancy-left convention on the birth contact. Reverse both ends
and the flux for the other orientation. For each private coin the
[native strict write](../../../electric.py) has amplitude +1/2 for upper
on the left and −1/2 for lower on the left. The words have electric
readings F and F−3 respectively, where F is the prebirth reading in
thirds. Keeping both coins leaves the normalized odd superposition.
The [full exchanges](contacts.py) interchange precisely these words
with amplitude one. Two occupied singles have equal loads throughout.

Use Z = +1 for upper left, −1 for lower left and let X interchange the
two words. Put B₀ = F−3/2. The seam reading is B₀+3Z/2. The one
[odd exchange](../../row_13/TAGGED_COMPOSITES.md) contributes (I−X)/2.
The electric part is the sum of squares divided by 18 times the relative
exposure a. All other bonds have identical electric costs on the two
words. Removing common scalars gives

    H = (−X + δZ)/2,     δ = a B₀/3,     Ω² = 1 + δ².

This is a calculation with the two locally accessible alternatives.
The equivalent polarization coordinates v=(x,y,z) give the signed
phase, quadrature and address differences. The release obeys

    dv/dt = Dv = (−δy, δx + z, −y),      D³ = −Ω²D.

The measured birth has v=(−1,0,0). Its address difference is
z(t)=δ(1−cos Ωt)/Ω², with initial second derivative δ. With a>0,
constant address probabilities throughout the undriven release are
therefore equivalent to equal seam costs. This also uniquely minimizes
the transition frequency over every real offset at Ω=1. A permanent
address mark instead gives v=0, so stationarity alone on marked copies
does not identify the minimum. The coherent sign and the switch
measurement are essential.

If the starting address is measured on a calibration copy, either
starting outcome gives switch probability p(t)=(1−cos Ωt)/(2Ω²).
At equal spacings of one exchange action,
cos Ω = p(2)/(2p(1))−1. The independently recorded prices and rate
bound Ω between 1 and 1.2 here, fixing the first cosine branch.
p(3) is a check. Every finite offset is bright since the switch
amplitude 1/Ω² is positive. This identifies the only positive
transition of the single active bond. No additional mobile stocks or
active links enter this assertion.

## Work of one charge responding to the other

An endpoint exchange along a path swaps the endpoints and restores
the intermediate holders by reversing all but the last exchange.
Contributions of intermediate stocks cancel edge by edge. Sending
A to the spare vacancy lowers the oriented target flux by one third
of a charge unit. The exterior changes are identical on the two
words. Reversing the writer after **either** possible target exchange
restores the route. The exposure changes δ to δ−a/3. B can read a
word by replacing its endpoints through two other paths and exchanging
across the target into a vacancy. Only the target cost changes on
that last step. The exact price is W=(1−2E)/18. In particular A
lowers E by one and raises W by 1/9. The [price table](records.json)
uses total electric work before and after each B comparison.

Average two independent start times differing by π/Ω. Rotation by π
negates the part perpendicular to (−1,0,δ), so the mean launch is

    v̄ = (−1,0,δ)/Ω².

It is stationary and equals the uniform phase average. Equal linear
averaging preserves the mean of every subsequent work measurement.
At δ=0 each individual launch already equals this mean. There is
no filtering by emitted charge or initial address. The signed excess
of upper over lower **energy** populations is 1/Ω. The response
enhances the direct work because the odd birth preferentially occupies
the upper energy line.

For one short write of duration ℓ at remaining time u the initial
change is ℓ (0,a/(3Ω²),0) to first order. Its free rotation changes z
at the meter by −aℓ sin(Ωu)/(3Ω³). The factor from z to E is 3/2.
The additional terminal write with probability ε adds ε/9 to the
mean price. Subtract the undriven blank and multiply by 9/ε. For
widths ε d exp(−su) at equal midpoint spacings d, the weak result is

    C = 1 + a d/(2Ω³) Σ exp(−su) sin(Ωu).

At fixed finite duration the derivative exists termwise by the
finite matrix exponentials. Take d to zero, then take duration to
infinity at s>0. The omitted integral is bounded by exp(−sT)/s
before the prefactor. Integrating and then taking the static limit
from s>0 gives

    C(s) − 1 = a / (2Ω²(Ω²+s²)),
    (C(s)−1)/(C(0)−1) = Ω²/(Ω²+s²).

The positive half point is exactly Ω for every a>0 and every
prebirth flux. Removing exchange keeps z constant for all pulses.
Removing the initial charge leaves the two vacancies invariant under
both primary service and full exchange. A permanent initial
which-address record makes the polarization zero, preserved under
every later unitary. Each gives C=1. Reversing the initial relative
phase reverses the induced part.

The [Lean lemmas](Birth.lean) check the drift polynomial, stationary
condition, invariance of the mean, impulse and half-point comparison.
The strict word identification, rotation solution, integration and
physical scope are argued here. The [numerical replay](measure.py)
uses both words of each private coin and every finite pulse.
