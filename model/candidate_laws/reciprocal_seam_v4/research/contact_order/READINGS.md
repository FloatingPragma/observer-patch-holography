# How do the observers measure the line?

## Preparation and charge

The [single-contact survey](probe.py) reads the probabilities for
each end and each sign. The gain g is arcsin of the square root
of the one-interval neutral arrival probability on the first
quarter period. Use the [dispersion](ORDER.md) to set the
occupied inputs. No work or return reading sets these controls.
Use the [alternating preparation](../internal_charge/WORK.md#price-the-occupied-guide)
with one charged track per occupied mode. Copies add their
generators during release. The inner product of two normalized
occupied products with column matrices U and V is det(U†V).

For each of 64 pitches occupy the two lower inputs at C−W.
Park one lower in a separate spin slot at B. The reference has
128 guide inputs and one parked input. For addition, bring the
stored lower to the positive stationary port. For withdrawal,
take one lower from the negative stationary port to the vacant
spin at B. Choose the initial store spin accordingly. The guide
has 129 or 127 inputs. On every term of the occupied product
there are that many changed outward readings, counted over all
tracks and patches. Their difference from reference is −3 or +3
in thirds. The store compensates.

The [work reader](banks.py) sums every charge square, the two
orders of the comparison and the contact and route signs on
matched copies. The stored spin has the same route energy.
The full 1280-dimensional calculation locates the two rest
doublets at the edges of the occupied and unoccupied levels.
All other levels lie more than one unit from C. The standard
deviation of the occupied energy is ‖(I−VV†)HV‖ in Frobenius
norm, below 10⁻¹⁰ in each bank. On the signed release the
raw work is 4.74505630 for addition and −4.67972166 for removal.
Each differs by +.03266732 from its ordinary price of ±6g.
That price is the independently measurable difference of three
neutral contact signs. The store has the same electric bill as
a guide address and the same common return price.

Two reversed orthogonal turns on the guide compare as −I on
each occupied spin. The reference gives +1 and each single
change gives −1. In a separate bank use 130 tracks for the
exchange comparison. Project two orthogonal spin inputs onto
the upper pair at each pitch, normalize and sum with equal
amplitudes. The chosen input path has a nonzero projection
throughout. The spin Gram matrix at each pitch is the identity
after normalization. The translate by two steps on any axis
is orthogonal by the sum of its phases. Translating two aligned
packets by that amount interchanges them, giving determinant
−1. Opposite spins give zero overlap. The filled pairs have unit
determinant under this translation. The sign depends on the
order preparation.

## Return from one patch

The [local experiment](local.py) uses a balanced splitter between
one B slot and one route at the first patch. Compare a bank with
that slot empty against the same bank with it full. A parked
spectator outside the interferometer balances the total charge.
The B slot carries the ordinary neutral supply while occupied.
Choose route z for either sign of the stationary input, without
combining different addresses. The initial splitter acts on every
occupied input. A detector mixes the two outputs at phases
1, −1, i and −i.

After subtracting the empty-slot probabilities the common
occupations cancel. At each phase r the difference is
|1+conj(r)F(t)|²/4, where

    F(t) = ⟨z| exp[−it(H−C)] |z⟩.

Weighting by r and summing reconstructs F. This holds even
when the common bank has nonzero load in the measured route.
The [control](test_meter.py) removes all common inputs and
checks the same difference with different individual readings.

Draw two independent integers uniformly from 0 through L−1.
Add their difference to a chosen central delay. The resulting
mean return weights each frequency w by

    [sin(Lw/2)/(L sin(w/2))]²,

with value one at zero. This follows by multiplying the two
finite geometric sums. At zero pitch the local route overlaps
just the chosen spin and sign, with weight 1/64. Every other
frequency in the selected code satisfies 1 ≤ |w| ≤ 2π−1.
The lower bound follows from the minimum nonzero pitch and
the upper bound from the contact spectrum. The remaining
weighted contribution is therefore bounded in magnitude by
1/(L sin(1/2))². The other route levels cannot enter on this
invariant spin code.

For the signed law take L = 64 and centres 64 and 128.
For the loss law take L = 256 and centres 256 and 512.
The one-contact bounds |d| < .04 and .01 respectively exclude
phase aliases at these separations. They follow from p ≤ 1/2
at the ordinary field step, using decreasing sin(ω)/ω for
ω between g and π. A probability error e adds at most 4√2 e
to the complex error radius. For observed mean z and total
radius r smaller than |z| the phase error is at most
arcsin(r/|z|). Subtract the phases, sum the two errors and
divide by the separation. Reject a branch crossing or an
unresolved signal. The negative signed line gives −.03912 to
−.02596. These windows apply only to the ordinary preparation.

## Inertia and the neutral comparison

Apply two small phases θ in turn on every positive link of
one axis. The [impulse experiment](impulse.py) compares a
closed path of b steps with idle, giving (1+sin(bθ))/2 on
0 < bθ < π/2. Use the occupied reference and one extra lower
or one hole. A fair coin selects one of the opposite route's
two spin ports. Twice the signed change from reference is the
transfer probability P(t) = A sin²(Wt), since the centred
two-band generator squares to W²I. The unknown strength A
cancels in P(2t)/(4P(t)) = cos²(tW). Both settings have
0 < tW < π/2 on the specified ordinary inputs.

| Rule | θ | b | t |
|---|---|---|---|
| Signed | 1/32 and 1/16 | 8 | 16 |
| Loss | 1/128 and 1/64 | 32 | 96 |

Fit W² against 2(1−cos θ). The intercept is d², the slope v².
Divide the positive energy by the slope to obtain the inertia.
The signed ideal value is .05295827 on all three axes for either
charge change. The two-count protocol has wide sampling intervals.

The [longer measurement](speed.py) uses a single charge on an
unfilled replica. Compare the selected pitch against a parked
reference priced at C. Average uniformly over four inputs.
For each input use a balanced comparison with the identity
return and retain every output port. The sum flag has probability

    ‖I+exp[−it(H−C)]‖²_F /16 = (1+cos(tW))/2.

At each stop intersect both inverse cosine branches and all
their translates with the surviving frequencies in [0,π].
The stops are powers of two through 4096 and their successors.
Reject missing or multiple final intervals. With frequencies
x,y at π/2 and π on one axis,

    v² = (y²−x²)/2,    d² = 2x²−y².

This inference uses neither the velocity of the neutral input
nor the local order probabilities. The loss law gives .783345
to .783359 on the lower and .785392 to .785405 on the upper.
The signed intervals overlap. Their common value follows from
the dispersion on this chart. The statistics alone do not prove
equality.

## A work meter with a local contact

The [meter](meter.py) couples one route at the first patch to
one store spin at strength g/256. The stationary input there
has amplitude 1/8, giving a two-mode resonant duration of
4096 intervals. Propagate all 256 selected inputs and the store
slot, including every off-resonant amplitude. The battery record
is tied to the selected store occupancy. Three neutral contacts
release 6g when that slot empties. The fine setting j uses two
neutral exchange comparisons with opposite phases ±jπ/512.
The symmetric input is an eigenvector at price

    f = 2g(1−cos(jπ/512)).

The low sector uses zero phase. The fine supply is high for the
occupied slot on addition and for the empty slot on withdrawal.
After subtracting a common constant, the store price is C+f for
addition and C−f for withdrawal. This control of the battery
by a load is an apparatus assumption. The work account covers
the prepared banks through disconnection. It excludes the cost
of building them.

Scan integer j from zero to 48 on the signed release and to 24
on the loss release. Subdivide the intervals adjoining the
largest calculated complete transfer probability into sixteenths.
The probability is the squared determinant against the target,
including the unchanged inputs. Also expose that target in the
reverse experiment. The [independent check](test_meter.py)
reconstructs the full transfer at a coarse setting by a separate
matrix exponential.

The dial alone does not determine the line. Let t be the absolute
store load change, r the corresponding stationary load change.
The initial interaction expectation vanishes. At switch-off the
sum and difference flags on site and store give occupancies P±.
The work of switching is S = g(P−−P+)/256. The field, guide
comparison, idle, store, coarse and fine changes sum to S.
Subtracting the common price C at fixed total count gives, in
both forward experiments,

    S = dr − ft + R.

Here R sums positive costs of vacancies in common filled inputs
and of particles beyond the common, addressed and store inputs.
Every such cost is at most 7g on this code. To bound R, read
the probability a of at least one common vacancy and the
probability b of at least one outside particle. For an occupied
product the probability of zero defects in one subspace is
det(I−K), with K the restricted occupancy for particles or its
complement for vacancies. This follows by projecting every
occupied input out of the forbidden space and taking the squared
volume. For vacancies apply the complementary minor identity.
The eigenvalues λ of K lie in [0,1]. Summing λ ≤ −log(1−λ)
gives the complete bound

    0 ≤ R ≤ 7g [−log(1−a)−log(1−b)].

The [reader](work.py) uses only the neutral clock, the fine
odd probability f/(4g), t, r, P±, a and b. It never uses the
order response to compute d. At the signed peak j = 33.3125
the switch contributes −.00002884. With numerical allowances
alone the two experiments each give .03265994 to .03267140.
The interval includes imperfect returns. Ignoring the switch
at the coarse maximum misses the energy.

## Withhold a spin measurement

Use the [alternating loop exposure](../internal_charge/READINGS.md#withhold-the-spin-response)
at a = π/8. This is a supplied phase on bookings. Its value
is checked by the two orders around each loop. Prepare the same
two-pitch pulse with spin s along the third axis. Write u = 2−cos a
and m = 1−s sin a. For the signed rule set B = g²(u²+m²)
and W² = d²+B. For loss set B = g²m² and W² = (d−gu)²+B.
These follow by squaring the two generators on the pulse input.
The opposite-route load is B sin²(tW)/W². The
[prediction](predict.py) uses only the unexposed survey and
loop flags. The six probabilities at 1, 2 and 64 agree with
numerical propagation on all three cyclic axis choices. Holding
the same order in both paths misses the late spin-plus fraction
by more than .02. Removing spin dependence erases the difference
between settings.

## Sampling assumptions

Use independent binary draws within each family, seed 311.
The 99% intervals for the local returns use 100 million trials
per probability across 32 probabilities. The impulse comparison
uses two million across ten settings per law. Long fringes use
100,000 per setting for both laws and both stocks together.
For M probabilities and N trials each, add
√(log(2M/.01)/(2N)) to the 10⁻¹⁰ numerical allowance.
The work experiment uses two million trials per probability
and two-sided exact binomial limits with a union bound over
eight flags times the number of tested settings across both
directions per law. Its sample selects the highest observed
return within the simulated grid. The numerical allowance is
a tolerance. These intervals address sampling under the supplied
apparatus and ideal occupied preparation. They omit systematic
errors in the implementation of those controls.
