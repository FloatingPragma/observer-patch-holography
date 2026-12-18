# Steering by a single yes-or-no question

[Guide and openings](README.md) · [Reader](detector.py) · [Bounds](steering.py) · [Tests](test_detector.py)

**2a · The question.** A route can bend through three directions and
leave the stations no control over where the signal goes. Can they
change the mean position in any of the three directions, with the
launch, field and hardware held fixed?

Yes, locally about a calibrated distribution. One programme works for
**all six openings and the branch**, even when their proportions change.
It uses only the five main stations. It could also leave the outlet
reading unchanged while the other five rates change. The effect is a
change in terminal probabilities. No single specimen has a continuously
adjustable position.

## The instrument

On each fresh copy either do nothing or ask one station at one matched
count whether it sees the negative. Keep its binary answer in an
orthogonal record. Sum over both answers at the end. Count through
**28** on every copy and read the negative position. The one question
changes interference. If every intermediate position is recorded anyway,
making one more copy of an existing answer has zero effect.

The [29 choices](registration.py) of count and station were selected
using calculated responses. We searched for independent columns by
pivoted QR and exchanged columns to improve the determinant. This
selection and the terminal count are calibration. The timing never
depends on a stock, an answer or even which opening is present.

## Why one choice of probabilities works for different preparations

Use each distinct starting charge report in the [table](README.md)
as a calibration batch. At each setting stack the final rates from
all seven batches, omitting the last site in each by normalization.
There are 6 × 4 + 5 = 29 independent slots. Let A have the 29 changes
from idle as columns. The [Collider](collider.mjs) supplies calculated
probabilities. The [interval calculation](steering.py) independently
encloses them. It factors the joint generator into commuting rotations
and spectator prices. With y the freely continued yes component and
v the freely continued input, sum |y|² + |v−y|² per site.

Each stored rate differs from this calculation by less than 6 × 10⁻¹¹.
The [interval determinant](test_detector.py) excludes zero even allowing
1.21 × 10⁻¹⁰ in each entry of A. Thus the 30 settings are affinely
independent. They span the possible **small changes** in all seven
terminal distributions jointly. Fewer than 30 fixed distributions
cannot span this 29-dimensional space by classical mixing. Steering just
three directions could require fewer.

For the actual command, let P subtract the mean of five numbers.
Stack the first four rows of P six times and the whole P once in the
corresponding batch order. Call the stack G. Solve A W = G. Prepend
to W the negative sum of its rows, giving a matrix U with zero column
sums. Its rows include idle. Interval solution gives

    sum of row norms of U < 333.

For a five-component vector u of norm at most one, choose the setting
probabilities

    p(u) = b + 0.003 U u.

Give each component of b 0.003 times the corresponding row norm
and share the remaining probability equally. All choices are positive
and sum to one. The final change from b is **0.003 P u** on the
five stations and zero at 787. This holds separately on every batch.
It therefore holds for any fixed mixture under both commands. The
calibration is on sharp preparations. Arbitrary coherent superpositions
of openings are outside this conclusion.

Let X contain the five positions as rows in any common rank-three
projection in the [survey](SURVEY.md). Set u = P X k for a sufficiently
small three-vector k. The mean shifts by

    0.003 Xᵀ P X k.

The matrix is positive definite because the five positions affinely
span the display. This proves an open set of three-component changes.
All receivers obtain the same u under translation. A changed projection
uses its own coordinates. There is no assumption of a Euclidean proper
ruler or a force proportional to this command.

## 2a · Calibration noise and withheld commands

The [count file](counts.json) uses independent aggregate multinomial
draws from the calculated rates. Each block represents 2⁴² copies
conditional on the named preparation. These are computer-generated
counts, with no claim that the archive contains those copies. The
large number tests a small signal and does not measure the cost of
preparing it. Use [the fixed seeds and order](detector.py).

1. Fit U and b from noisy counts at the 30 settings. The fitted
   inverse has maximum absolute row sum below 116.
2. In each of the two distinct local displays, use the three gradients
   in [the phase protocol](STEERING.md). Normalize each P X k to
   length one and use both signs. Draw fresh counts from the resulting
   random settings. The predicted half difference is 0.003 u, padded
   by zero on the branch. This is a holdout of command counts following
   response calibration. It makes no prediction about a fresh law.
3. Across the 1,512 rates, including calibration, use a budget of
   1,600 and failure probability 0.001. Hoeffding's inequality gives

       ε = sqrt(log(3200/0.001)/(2 × 2⁴²)) + 5 × 10⁻¹⁰.

   The last term covers stored-rate rounding and renormalization for
   up to six outcomes. The second sample's bound holds conditional on
   the first. The calibration perturbation obeys 116 × 29 × 2ε < 0.01.
   The signed half difference of two probability vectors has absolute
   sum at most one. Calibration therefore costs at most ε per final
   component, and fresh sampling costs another ε.

The largest error is **4.06 × 10⁻⁷ or less**, within 2ε. To check
the rank of the realized response directly, centre the n positions
including the outlet where present. Multiply the three observed
half differences by their transposed position matrix. Subtract
the position matrix spectral norm times √(3n) ε from the smallest
singular value. The lower bound exceeds **0.00019** in every case.
This last test concerns the programme actually run, so only its
fresh count uncertainty enters.

## 2a · A different apparatus with a supplied phase

The [phase test](STEERING.md) supplies a local phase on the negative
projector. The preceding binary test needs no such operation.
After eight lists pulse one projector, then continue for one list.
An output probability has the form a + b cos θ + c sin θ since the
amplitude has just two terms. Half the difference at ±π/2 is c,
the derivative at zero. Call the derivative matrix R. Copying the
whole negative location before the pulse eliminates the response.

The [independent calculation](independent.py) differentiates amplitudes
directly. The odd responses for both signs of the three spatial
gradients agree with R applied to the phase profiles to within
2 × 10⁻⁶ in every terminal component. For a profile of range L,
centre its diagonal generator so its norm is L/2. Three commutators
with a probability projector then have norm at most L³. Taylor's
remainder for the odd part is at most L³/6, which also passes.
All 14 three-direction matrices have smallest singular value above
0.00003. The largest absolute entry of Xᵀ(R−Rᵀ)X exceeds 0.1 in
each case. A scalar multiple of the identity cannot describe these
responses.

On either blank-link endpoint launch, the symmetric part of R
exceeds 0.02 times the identity on zero-sum profiles. The
[ball calculation](steering.py) checks all leading minors after
subtracting that bound in the basis eᵢ−e₄, indexed from zero.
It passes for distinct and equal positive colours. Each exchange
only permutes colours. At fixed terminal charge arrangement two
histories differ on the two positive inputs by identity or swap.
The electric terms and questions are colour-blind. Thus the response
is affine in the initial expectation of that swap, from zero for
orthogonal colours to one for equal colours. Separable colour inputs
lie in this interval by the squared overlap formula and convexity.
The same bound follows for them all. For an antisymmetric pair the
expectation is −1. Twice the distinct response less the equal one
fails the bound on both launches.

A separate calculation using the exact six path weights, with the
pulse after **three** lists and the readout one list later, gives
a bound of 0.03 on the same subspace. This timing was selected by
calculation. These are finite response bounds for supplied pulses.
No identification of phase gradient with physical momentum enters.
