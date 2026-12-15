# Weighing one delivered excitation by two separate readings

**2a · L and R read their own arrivals.** Label the extra
occupation by s = +1 and the vacancy by s = −1. A blank
uses the same filled reference and an independent source
flag, with the delivery routed to a spare bank. A terminal
reading is one occupation bit. The contrast is s times the
loaded rate less s times the blank rate. The difference of
the input occupation matrices is a signed projector, so
the contrast after any common one-body motion is a single
transition probability. This subtraction also counts the
moved reference.

[Terminal rates](detector.py) · [Count reader](read.py) ·
[Full matrices and controls](test_paid.py)

## 1 · The phase from two stops

Use the [prepared profiles](WORK.md) in both rails. On the
moving rail impose a uniform link phase θ = 1/T along the
third axis. Here T = 2ⁿ. Set x = mT, y = cT sin θ,
z² = x²+y² and c = g/2. For the moment set d = 1 in the
[guide](../TRANSFER.md). In the input and opposite mirror
profiles the generator times T on spin up is

    [ s x    y  ]
    [  y   −s x ].

Its square is z²I. Relative to the parked rail the return
at jT is

    Gⱼ = exp(i s j x) [cos(jz) − i s x sin(jz)/z].

Split into the two rails equally and reunite with a phase
φ on the moving rail. Measure the input port on one output.
The signed contrast is |1+φGⱼ|²/4. Subtract the contrasts
for 1 and −1 for the real part, then −i and i for the
imaginary part. At j = 1,2 these give

    G₁² − G₂ = exp(2 i s x) (y sin z / z)².

The positive factor removes the kinetic phase from the
argument. Multiply that argument by s/2 to infer x.
The [path bound](../SCALE.md) gives 0 < x < .35 for
n ≥ 8. This selects the branch before the measurement.
A common price on both rails cancels. Keeping a distinct
record of the chosen rail kills the interference and
leaves the price unresolved.

## 1 · The kinetic reading without a phase comparison

Use only the moving rail. Subtract the input-port contrast
from one to obtain Bⱼ = (y sin(jz)/z)². Hence

    z = arccos √[B₂/(4B₁)],       x = √(z²−y²).

An isolated equal-charge contact on the short branch gives
sin²g for the turn probability. This calibrates y using
the chosen relation c = g/2. In [free propagation](TRAVEL.md)
a separate moving signal calibrates y. Both settings have
0 < z < π/2 by the coupling bounds.

Withhold diagonal motion until 3T. Give all three axes
the same push. In the opposite profile the outgoing spinor
from spin up is proportional to (1,1+i). With Z² = x²+3y²
the predicted contrasts on down, X positive and Y positive
are respectively

    (2, 5/2, 5/2) × (y sin(3Z)/Z)².

Use the phase interval and the neutral calibration only.
The factor sin(3Z)/Z decreases for 0 < 3Z < π, as follows
by integrating t sin t from zero to 3Z. Bounding the two
factors separately encloses each prediction. Reversing
the Y coupling changes only the Y test among the three.
The altered guide with speed 3c/4 keeps the phase reading
and fails the common kinetic calibration.

## 2a · Counts, approximation and work

Each setting uses 2⁵⁰ independent synthetic attempts.
The [first replay](__main__.py) uses seed 4077605816
for the tags and the seed pair (4077605816,1) for the
filled supplies. Use the actual number N admitted in
each conditional bank. Conditional on N the detected
count is binomial. Each marginal has half width

    √[log(2 × 65536/.01)/(2N)] + 4 × 10⁻⁸.

Hoeffding's inequality and a union bound give at least
99 percent simultaneous coverage of the ideal rates for
up to 65,536 marginal comparisons. This presumes the
declared shot model. It excludes apparatus drift and
preparation uncertainty. For Gⱼ sum the errors in each
quadrature and take the Euclidean radius rⱼ. For
D = G₁²−G₂ use r = r₁(2|G₁|+r₁)+r₂. A disc missing
zero gives half-angle error arcsin(r/|D|)/2. The kinetic
reader takes extreme ratios and refuses an unresolved
branch. Price intervals divide by T.

For h pushed on b axes, 1−cos θ ≤ θ²/2 gives an omitted
operator norm at most a b/(8T⁴), a = g/4. Integrating
the difference of the two unitary evolutions bounds a
single occupation error by twice the elapsed count times
this norm. Even at 3T with b = 3 this is at most
9a/(4T³), below the additive allowance. The numerical
checks use full matrices at n = 8,16 and integer minor
bounds on the rest line at all six depths.

The [switch calculation](source.py) reports mean work
for the d = 1 push. Its initial expectation on the
reference and the prepared parity is zero. Returning
the moving rail to rest after jT costs, per occupied
negative line and spin,

    wᵢ = 2mᵢ [ν sin(Eᵢ jT)/Eᵢ]²,
    ν² = b(c sin θ)²,       Eᵢ² = mᵢ²+ν².

The blank costs twice the sum over internal lines.
An extra occupation or vacancy blocks one such
transition and subtracts w₁. The split rail averages
the two bills on a loaded trial. Recombination at
equal rest generators preserves the total price.
The occupation error allowance applies to one reading.
An error bound on total work would have to include
the contributions of every occupied mode.
