# From the terminal counts to the frequencies

The [plan](PLAN.md) fixes the homes, fresh launches and stops.
The [line calculation](SPECTRUM.md) gives the calibration for
a single mark with equal electric prices. It also says which
part of this inference can fail when the fields change.

## First reader · positions and electric changes

After release at zero, P asks at each home if it has the mark.
Q asks at each contact whether either end has it. Thus the
probability of a yes at contact j is the sum of P's two
neighbouring rates. For nonzero charge contrast Q can also ask
if the link has changed. Its probability is the sum of all
position rates strictly beyond j. The [checks](test_line.py)
use the raw questions, including the small probabilities.
Each question uses fresh copies. The mean velocities use the
[original two sharp calibrations](../README.md), retaining the
first moments at every stop and all final counts.

Let n be the number of homes and L = n²/6. Delay by the sum of
20 independent discrete uniforms of width L, then by a further
sL whole lists, s from 0 to 7. A beat at difference x has its
amplitude multiplied in magnitude by

    |sin(Lx/2) / (L sin(x/2))|²⁰.

This follows by summing a geometric series before taking the
product of the independent averages. In the equal-price spectrum
for n = 12, 24, 48, 96 the smallest positive difference is Ω₁.
Only modes 0 and 1 realize it. The factor exceeds 0.09 there and
is below 1.2 × 10⁻⁹ at every other positive difference. The
[finite check](test_line.py) enumerates all pairs. The sum of
absolute coefficients of the amplitude at one site is at most
one by Cauchy–Schwarz on the two eigenvector rows. Hence the sum
of absolute coefficients for its probability is also at most
one. Add the indicated remainder per site for a larger region.
For the retained frequency 0 < LΩ₁ < π. These branch and
leakage bounds use the proved spectrum. A different field
profile requires a separate check before using either bound.

Each filtered rate is thus a constant and a sinusoid up to the
remainder. Write dₛ for successive differences. They obey

    dₛ₊₂ + dₛ = 2x dₛ₊₁,           x = cos(LΩ₁).

The [reader](reader.py) takes the larger central difference
in magnitude among the first two triples of differences at the
launch, solves for x and tests the residual at every subsequent
stop and every home. The contact panel also solves for the
frequency independently. For a single rate error e use 2e on
each difference. An estimate X from central difference d has
error at most 2e(1+|X|)/(|d|−2e) when the denominator is positive.

At each home the quantity d₀²+d₁²−2x d₀d₁ is proportional to the
squared sinusoidal amplitude independently of its initial phase.
For the beat with the uniform column this is proportional to
p₁(j) in the [intensity formula](SPECTRUM.md). Compare its signed
cosine sums at every spatial index 1 through n−1. The winning
sum must beat every other sum after propagating errors through
the quadratic. This reads the spatial index separately from the
temporal frequency. The kinetic coefficient uses k = mπ/n.

## Second reader · an arm held beside the launch

Keep the first extra home attached by a link prepared at −2.
A single visit splits the mark. Release the line and keep
exchange to the spare off. Recombine by another visit. If A is
the return amplitude relative to the parked arm, the probabilities
at the launch and the spare are |A−1|²/4 and |A+1|²/4. The
difference in the opposite order measures Re A. Both visits
include the same electric price on both arms. Every outcome
outside those ports remains in the denominator. A sharp
record of the arm removes the interference.

Use the same eight stops. The parked arm supplies the reference
at zero, so the first frequency can be read relative to that
branch. Separately increase the width to n². The factor above
then falls below 2 × 10⁻¹⁴ at every nonzero difference. Re A
averages to the uniform weight 1/n within this tolerance.
The [meter replay](meters.py) sums the averages by doubling
finite intervals. It uses no eigenvector as an input.

## Third reader · price from the signs of individual exchanges

Use separate trials with the two extra homes carrying label 3.
They sit next to the launch together with the first line
contact. Route the pair in question to these two line seats
by whole swaps, preserving coherence. A whole swap takes two
visits. All stocks other than the mark have the same charge
and all squared prices stay fixed. For seats a,b and helpers
u,v take the four visits au, ab, av, au. Ask if both helpers
return to 3. Expanding (1−i)(I+iS)/2 for each swap operator S
gives i(I−S_ab)/4 on acceptance. Equal data labels give zero.
Hence the acceptance probability is one quarter of the odd
weight. The [Collider](line.mjs) also evaluates the four visits
directly on both data orders. Query a separate copy before
each respective exchange and add four times the acceptance
rates to estimate the bill O in units of π/2.

For m = 1, 2 mix the sharp starts j with probabilities
(1 ± cos((2j+1)k))/n at k = mπ/n. Delay with width n², as
above. The dephased mode weights differ by 1/(nr) at m,
by −1/(nr) at n−m and by zero elsewhere, by cosine
orthogonality. From the two bills obtain

    D = n(O_minus − O_plus)/2 = cos(k)/r²,
    Ω = asin(cos(k)/D − 1),        Oₘ = 1 − √(D cos(k)).

These use the [derivative calibration](SPECTRUM.md). No
frequency estimate from the other readers enters the inversion.

## Several wavelengths on one line

On the twelve-home openings use the second reader with the
moving branch routed to each j before release and returned to
the launch after it. Permutations on the line fix the parked
branch up to the common phase. The measured contrast is
∑ pₘ(j) cos(tΩₘ) for t whole lists. Multiply by cos((2j+1)k)
and average over j. For each of m = 1 through 5 orthogonality
leaves just the paired frequencies Ω and π−Ω. The resulting
reading y is zero for even t and cos(tΩ)/(nr) for odd t.

The [inverse](bands.py) uses y₃/y₁ = 4cos² Ω − 3 on the branch
0 < Ω < π/2. For t = 21 and 23 refine with yₜ cos Ω/y₁
only where the earlier interval fixes a monotone branch. Check
the unused odd stops and every even null. The estimates use the
pairing and spatial pattern, without inserting the predicted
frequency at any mode.

## Finite counts

The [position](signals.json), [meter](meters.json) and
[cosine](bands.json) receipts use grouped binomial and
multinomial draws on fresh copies. For each of fewer than
100,000 raw frequencies and weighted estimates use exception
probability at most 2 exp(−32), then sum these probabilities.
For N trials Hoeffding gives √(16/N) for one rate. Add
2 × 10⁻¹⁰ in probability for rounding and numerical replay.
The velocity slope is a weighted sum of independent Bernoulli
frequencies. Multiply the sampling allowance by the Euclidean
norms of the sharp inverse weights and the regression weights.
For numerical rounding add the probability allowance times
their absolute sums.

For the price difference, within a matching the odd projectors
on the one-mark sector are orthogonal. Their total acceptance
probability is at most 1/4. Over b matchings and both lotteries
the variance of the signed sum of counts is thus bounded by
N times b/2, plus rounding. Bernstein's inequality gives
√(64(b/2+2(n−1)ε)/N)+32/N on the sum of rates, with ε =
2 × 10⁻¹⁰. Add 2(n−1)ε for the input probabilities. The
long delay leaves at most n times 2 × 10⁻¹⁴ per sign by
Cauchy–Schwarz on the dephased matrix entries, within this
allowance. Scale by 2n for D. These are sampling bounds.
The comparison of two numerical implementations checks their
agreement. It does not bound physical calibration error.
