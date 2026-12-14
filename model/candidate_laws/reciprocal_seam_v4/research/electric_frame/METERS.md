# How much work follows one lower?

## Two rails

Let M be the [electric comparison](CONTACT.md) on all 120
addresses. Use the same three perpendicular half turns a, b and
ab as the [motion experiment](../turn_pairs/LAW.md). With Lⱼ
the corresponding left action set Dⱼ = i(Lⱼ−Lⱼ†)/2. Each flag
vanishes on even addresses. On odd addresses it equals iLⱼ,
squares to identity and anticommutes with the other two. Indeed
the two orders of different half turns differ by Z and each
squares to Z. The three flags commute with M since the twelve
vertex actions form a conjugacy class.

At a periodic pitch p the [declared release](contact.py) is

    H = [ M   B  ]     B = (g/3)(uI + i Σ Dⱼ sin pⱼ)
        [ B† −M  ]     u = Σ (1−cos pⱼ).

The cosine and sine terms come from the two opposed steps
with weights (I±Dⱼ)/2. Squaring on a column of M of price λ
gives E² = λ²+sκ, where s = (g/3)². On odd columns κ is
u²+Σ sin² pⱼ. On even columns κ is u². Pair the two rails
by the unitary part of B when u is positive. Each pair has
energies ±E. At u = 0 the rails decouple. Only the zero pattern
has u = 0. On the [filled guide](FILLING.md) the lowest
addition thus costs m = g(1−cos(π/5)). In the continuation to
variable pitch the inverse curvature of the positive low line at
zero is m/s. Its units use the receiver spacing and matched
counts. No continuum velocity calibration enters.

## A work reading with no supplied spin column

A couples an occupied parking slot to just the identity address
on the first rail at zero pitch. The [colour store](../turn_pairs/READINGS.md)
starts high. Its change over n links with zero initial field is
d = n/108. B measures the one-link sum flag against idle at 128
counts. For that probability p the price per link is
acos(2p−1)/128. For a neutral transfer probability p the rate is
asin(√p) on the first rising branch. A separate 32-count neutral
exposure gives the contact gain b = asin(√p)/32 = g/64.
The parking slot has zero internal comparison price by design.

The [supply](supply.py) evolves the high input of price d and
all 120 low inputs with generator M, with only the one coupling
b. For withdrawal from the filled second rail use Mᵀ, the
negative transpose of that rail. Survey n = 0 through 170 and
counts 128, 256, 512 and 1024. The band covers 0 to 2g. With
50,000 simulated trials per setting the simultaneous 99%
Hoeffding allowance is .010875 rounded up. The first resolved
majority is at n = 16 and count 1024. No smaller range can
give a majority at those times within the intervals.

Write y for the high amplitude, x for the low column and
p = ‖x‖². Read a and c on separate copies at the two combination
ports |y±x₀|²/2. Switching off costs W = b(c−a) per attempt.
Here p = .60535324, W = .00133221 and the transferred mean
d+W/p = .15034887 includes more than one line.

Apply two passes of the seven delays t = 1,2,4,8,16,32,64
relative to the colour reading. Continue on the sum flag

    Qₜ = (I+exp(−it(M−dI)))/2.

Each complementary difference flag terminates its path. Both
operators commute with M and the sum of their squared moduli
is identity. Thus they preserve the total mean over both
outcomes. On each rejection measure a uniform vertex comparison.
Twice g times the joint probability of rejection and difference
there gives its work per initial attempt. With r their sum and
q the final acceptance the [work balance](Reading.lean) gives

    q = .59937194,     r = .00110976,
    retained mean = (dp+W−r)/q = .14999770192.

The exact-kernel numerical width is .00000597. The next price
exceeds .54269. The fraction outside the low pair is at most
the mean excess over m divided by that gap above m, below
1.7 × 10⁻¹⁰ in the spectral calculation. For the [counted
intervals](README.md) use fresh samples of two million per
setting and invert both binomial tails at .01/32 over sixteen
proportions. The uncertainties include calibration, misses,
both switch flags and the refused work. They concern the
declared simulator and its relative parking price.

## A clock reading without the store

Prepare another sharp lower at the identity address of an empty
first rail. Compare three matched counts against idle 64 times,
keeping the sum output each time. The [independent filter](impulse.py)
retains .0006349553 of the inputs. Its ledger includes the work
and probability of all 64 possible first refusals. The input
mean is g. Left translation invariance makes the initial
weight of the lowest two columns 2/120 at every sharp address.
The retained spectral weight at λ is multiplied by
cos(3λ/2)¹²⁸. All other prices lie between .54269 and 1.42081.
The largest absolute cosine there occurs at the smaller endpoint.
The unwanted to wanted ratio is bounded by

    59 (cos(3 × .54269/2)/cos(3 × .15/2))¹²⁸ < 2 × 10⁻¹⁸.

Kick the launch to (π,0,0) or (π,π,0). Here κ equals 4 or
16, the sine terms vanish and β = g√κ/3. On the low pair
the first and second amplitudes are

    a = cos(Et) − i(m/E) sin(Et),    b = −i(β/E) sin(Et).

C reads z = |b|², x = |a+b|²/2 and y = |a+ib|²/2 on separate
copies. At two counts (x−1/2)/z gives ρ = m/β. With
f = √(1+ρ²), the two readings (1−2zf², (2y−1)f) give the
cosine and sine of 2Et. Enclose each rectangle of possible
pairs in its circumscribed disk. The tangent angles enclose
the possible phase. Intersect all windings successively at
1, 8, 64 and 512 counts. The reader rejects ambiguity.
The starting interval (0,π/2) follows from m ≤ g and β ≤ 4g/3.

Two million independent simulated trials per setting give a
simultaneous 99% allowance √(log(68/.01)/(2n)) + 10⁻⁸ for
30 input and four withheld rates, including a preparation
margin. The two energies lie within .544654 to .544666 and
1.057880 to 1.057891. Eliminate the two unknowns by

    m² = (4E₁²−E₂²)/3,     s = (E₂²−E₁²)/12.

The positive solution gives s between .0685375 and .0685404
and m/s between 2.18783 and 2.18910. The negative rail is
accessible in an empty apparatus. This fit measures dispersion
there. The same [loaded and ordinary comparison](FILLING.md)
tests the cost of adding a charge above an occupied reference.

## Predict a third axis and reverse it

The projection of the identity address onto the low pair is x.
Normalize it. Left and right h agree on identity and commute
with the projection, so L(h)x = ix. On the pair L(h) has
eigenvalues ±i. Thus the mean of Dⱼ equals half the spin trace
of L(aⱼh), since the trace of L(aⱼ) vanishes. The three chart
products have indices 82, 101 and 91 and orders 3, 5 and 10.
Their spatial traces are 0, (1+√5)/2 and (1−√5)/2. The square
of a spin trace is one plus the spatial trace and the orders
fix the signs. The three means are −1/2, −cos(π/5) and
−cos(2π/5). This uses the [spatial doublet](../charged_words/SPIN.md).

Use p = (0,0,±π/2) at four counts. On transfer the normalized
spin column is (I∓iD₃)x/√2 up to phase. Since D₁D₂ = iD₃ the
first flag has means ±cos(π/5). With E² = m²+2s the transfer
probability is P = 2s sin²(4E)/E². The joint plus probabilities
are P(1±cos(π/5))/2. The [site calculation](receiver.py)
uses four individual shifts with uniform transverse inputs,
the native lower return and every signed address. It uses no
fitted coefficient. The second rail receives B†.

| Reading | Predicted interval | Site probability | Hits in two million |
| --- | ---: | ---: | ---: |
| Forward transfer | .85821 to .85855 | .858377 | 1716988 |
| Reverse transfer | .85821 to .85855 | .858377 | 1717053 |
| Forward joint plus | .77626 to .77656 | .776409 | 1552445 |
| Reverse joint plus | .08195 to .08199 | .081968 | 163638 |

The kick costs zero on the initial first rail. Undoing it
changes the mean by −2mP = −.25751. This is the incremental
work. The [other occupied columns](FILLING.md) also respond.

## Do the preparations exchange alike?

Send the supply and clock preparations down the two arms of
the [junction](../flux_turns/EXCHANGE.md). Their squared
overlap is .99999999988. The [two-address experiment](exchange.py)
gives difference probability .99999999994. A conjugate partner
or two sharp identity inputs give 1/2.

The full occupied guide also needs exchange on unfiltered
donors. Decode the addresses coherently into the controller
and apply the local correction word directly to each crossing
material lower. The command at the end of each crossing is I
or Z. It preserves the lower and Z contributes −1, regardless
of the stored address. The two paths ACBACB and ACBBCA pay
the same successive field squares 9, 18, 27, 18, 9 and 0.
One has a single Z and the other has two. The relative sign
is −1, or +1 with idle ports. This supplies the occupied
interchange of the [sorting construction](../turn_pairs/OCCUPATION.md)
without an additional odd address preparation. The control
of these words is part of the law.

## What price does a neutral partner compare?

D keeps the prepared address while exchanging only the material
with E's upper. Use two single [v4 pulses](../../dynamics.py)
separated by t counts. During the pulses disable the internal
comparisons. During the hold D pays M₅ or M₄, E parks its
stock, and the link always pays the square of f or f+3 divided
by 108. For a pulse U on the two words (5,4) and (4,5) put

    A = 2|U₁₀ U₀₀|²,
    φ = t((f+3)²−f²)/108 − arg(U₁₁/U₀₀).

Adding the two transfer amplitudes gives upper probability
A(1+cos(tΔ+φ)) for price difference Δ. The neutral constant
of price zero lies outside the retained right response +i.
The reachable neutral price is g. The native inverse-word
control instead gives 2g−m. At f = 0 and four counts the
[direct evolution](partner.py) gives .006432 and .862225.

The fields 0 and −3 reverse φ. Their sum and difference
resolve the two quadratures. Intersect windings at 1, 8 and
64 counts with |Δ| ≤ 2g. With two million simulated trials
per setting the 99% allowance over eight rates is
√(log(16/.01)/(2n)) + .00005 including the preparation
margin. The measured difference lies between .635306 and
.635484. At count seven the withheld fields −1 and −2 give
.482616 and .262749, within the respective predictions
.48228 to .48291 and .26242 to .26305. All four switch
contributions sum to the mean final field change. This tests
a material exchange with an address held at D. It establishes
no autonomous weak transition.
