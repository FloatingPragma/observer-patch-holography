# What an empty interval measures

[Comparison and registration](README.md) · [D's word comparison](../returnpair/README.md) · [Source readout](../coincidence/CENTRE.md)

## Order from returns

D keeps a pair of instructions for preparing a probe. Execute
one, randomize the second logical index, perform the fixed reversal
comparison and replay the other list backwards. Ask only whether
the signal reaches D. For independent choices of the two words let
the signed means of the first logical index be u and v. The
[return identity](../returnpair/README.md) gives

    8 c(u,v) = 1 − u·v,      8 c(u,u) = 1 − |u|² = sᵤ².

A service ends at the first successful delivery. D counts record
highs of independent ranks among earlier misses. At success chance
p the tick count is Poisson with mean −log p. Use this statistical
duration t in D's own comparison. The receiver accepts one leg of
the comparison if

    c(u,v) ≤ √(c(u,u)c(v,v)) cosh t.

This is the zero-drift boundary of the [two-word test](../returnpair/SCALAR.md),
with the timelike side included. Thus the delay threshold D(u,v)
is the inverse hyperbolic cosine of the normalized return. All three
rates can be compared without knowing either bearing. This order
is a property of the prepared detector comparisons. Its identification
with signal transit between freely moving bodies is unproved.

**Two realizations.** The [Collider](return.mjs) tests five instructions,
each of four intermediate operations and all ordered pairs. The
[OPH calculation](contacts.py) uses the delivered odd DB input on
the registered eight seats. The signed means of the words are +Z,
−Z, +X, +Y and (1,1,−1)/2. Independent mixtures give the central,
three axial, oblique and displaced settings. A shared hidden word
on both halves would change the self return.

One realization uses a neutral among vacancies, with the original
seven fields. The other supplies one negative among identical
positives. Orient all edges away from D. At D start with −2 on every
link. Moving the negative through a link adds four. On a tree the
links on the route from D are then +2 and the others −2. The odd
DB preparation includes both matching link configurations. The price
is 28/108 on every placement, against 2/108 for the neutral. On each
active edge ij the remaining generator in both cases is

    (π/4)(|i⟩−|j⟩)(⟨i|−⟨j|).

The two sequences therefore give identical probabilities for every
word, even with arbitrary retained position answers, on their
respective coherent input spaces. Tracing the distinguishing links
before the charged comparison would lose coherence. The charged
realization is a supplied preparation on the same enrollment.
The [control](test_diamonds.py) with vacancies around the negative
changes a return rate by over 0.10. Starting the charged instrument
at −1 changes one by over 0.07. The two successful instruments have
different additive prices, so the timing agreement alone cannot fix
a rest energy.

## First shared answer

Hold the central probe at u. Along D's statistical service use
independent proposed comparisons with intensity ρ per unit service
and uniform scatter location v in the unit ball. This uses the
[uniform limit](../../scatter/README.md) as the proposal law.
It is an apparatus input. The population in the simulator is Poisson.
The initial report must be comparable to the proposal at delay t
and the proposal to the closing report at delay T−t. Require
independent answers on two fresh copies of the shutter held at u.
Keep the split retries and the possibility of no answer. Write Q
for the probability of one answer. A proposal qualifies with
probability Q² given the two delay tests.

The probability p₀ of no qualifying proposal is the survival
probability of the first reply. Put x = sᵤ² sinh²(T/2). Then

    −log p₀ = ρ Q² I(x),       I(x) = log(1+x) − x/(1+x).

**Proof.** At delay h the single-leg region has
1−u·v ≤ sᵤ sᵥ cosh h. Complete the square in v and put
A = 1+sᵤ² sinh² h. The ellipsoid has centre u/A, axial radius
sᵤ² sinh h cosh h/A and both transverse radii sᵤ sinh h/√A.
The smaller leg decides. Integrate the product of the three radii
from zero to T/2 and double. With w = sᵤ² sinh² h this gives
the integral of w/(1+w)² from zero to x. Thinning the Poisson
population proves the formula. The [checks](test_diamonds.py)
also integrate the angular threshold directly.

Use (T,ρ) equal to (log 2,512) and (2 log 2,32). Divide the
two exponents by their intensities. Their ratio is
I(9sᵤ²/16)/I(sᵤ²/8). It decreases strictly with sᵤ². Indeed the
elasticity x I′/I decreases because x² > 2(1+x)I(x) for x>0.
The difference vanishes at zero and has derivative
2(x−log(1+x)). Thus two empty fractions identify both sᵤ² and Q,
even if the source strength and position are withheld. The
[decoder](reading.py) brackets the root by bisection. The 128
intervals for sᵤ² cover their prepared values with half widths
below 0.00000015. Allowing a different unknown intensity for
each window loses this identification.

## Local clock and spatial area

As T tends to zero, I(x) = sᵤ⁴ T⁴/32 + O(T⁶). At increasing
intensity, any fixed interior quantile of the first reply scales
as the inverse fourth root of ρ Q² sᵤ⁴. Use the same quantile
at the centre with a fair shutter to calibrate the rate. The
relative clock rate is then

    N(u) = sᵤ √(2Q).

The finite-window inference uses the exact I above. It needs no
extrapolation of raw waiting times. For a varying shutter within a
shrinking interval continuity gives the same local limit. The
finite formula uses a fixed receiver setting throughout the window.

Define the spatial ruler by a short two-way comparison timed on
that clock. Its squared length in central radius units is N² times
the quadratic part of D(u,v)². Expanding the normalized return at
v = u+du gives

    D² = |du|²/sᵤ² + (u·du)²/sᵤ⁴ + O(|du|³).
    dℓ² = F (|du|² + (u·du)²/sᵤ²),      F = 2Q.

Thus on this comparison the area of a small transverse parallelogram
from its two radar lengths and included angle changes by F and
volume by F^(3/2). A separate angular information survey and A,C
renewal clock supply the [held measurements](../coincidence/centred.json).
The vacuum gives F = 1. This is a local ruler constructed from the
clock and the order. The clock and ruler in this paragraph are not
two independent pieces of evidence.

**How much of the rule is selected?** Replace the double requirement
by any fixed random rule on the two answer bits. With retention
probabilities a,b,c,d on 00,01,10,11, the probability of acceptance is
P = a(1−Q)²+(b+c)Q(1−Q)+dQ². Matching the clock at three distinct
Q values requires P = 4P(1/2)Q² as a polynomial. Hence a=b=c=0.
Within this class only the joint response survives, up to a constant
thinning. A copied answer gives P=Q and the wrong rate. Independence
is essential. At a single setting correlated answers can preserve
both marginals while giving any joint probability between
max(0,2Q−1) and Q.

## Displaced clock and area at the centre

For the [centred shutter](../coincidence/CENTRE.md) define
z = √2 β using the [reference calibration](../coincidence/reference.json).
In a filter with vector b, B=b·u and x=E B²/28,

    Q = 1/2 − z sᵤ x/(1+4x²),     E = ±gain²/36.

The simulation uses the admitted pilot weights and the confirmation
rule. It never uses this last expression to set the source. The
reference estimate β is a common calibration input. At a fixed setting
a blind control has Q=1/2. Relative to it, the squared normal rate
is the square root of the ratio of empty exponents. The proposal
rate, finite-window factor and any common overall duration cancel.

At the displaced rest setting B=2/5, sᵤ²=3/4. The mark prediction
is 2Q. The [full-information continuation](../centred/README.md)
subtracts 2Q_B²/[Q(1−Q)] from this squared rate, where
Q_B = −5(1/2−Q)(1−4x²)/(1+4x²). The subtraction is the same on
both signs. The direct test averages the two measured ratios. It
does not impose a complementary sum. Its common-gain resolution is
insufficient. There is also an exact distinction if the two-word
order holds on all nearby events. The full-information metric adds
a positive multiple of dQ⊗dQ. A mark-null direction k with dQ(k)
nonzero becomes spacelike. At Y take the rest normal plus the
transverse Z direction. Then ds(k)=0 and dB(k)=1. This argument
requires that order on the displaced events, beyond the finite
clock observations.

**Ten area predictions.** For the separate fit of the sharp profile
use the complementary drives. The difference of the two square
roots of empty exponents divided by their sum gives Q₋−Q₊. Invert
on |x|<0.001 and sum the three projections at radius 0.8 divided
by 0.64. This yields λ=|b|². The ten [normal settings](../panel.py)
predict the held normal and tangent by linear inversion. No held
outcome enters that step.

At the centre F=1 and its first derivatives vanish. With r=|u| and
unit direction v, F=1−zE(b·v)²r²/14+O(r⁴). In units of 4π times
the corresponding power of the radius scale, the signed changes at
a fixed small coordinate radius R are −zEλR⁴/42 for area and
−zEλR⁵/140 for volume to leading order. Keeping volume fixed
therefore adds zEλR⁴/70 to the area. Dividing the opposite-drive
area difference by 16π times the squared scale gives
−zEλR⁴/210+O(R⁶), in the [entropy convention](../centred/README.md).
The first-response instrument recovers the calibrated central
coefficient. The calculation uses the spatial profiles on the
given cuts. It does not extend the central source identity to a
region or identify a stationary light cone with those cuts.

## Count precision

Each row of the [receipt](replies.json) gives empty counts at the
two service durations and the copied control. The control halves
the intensity in the first window to match the fair centre.
Rows follow [the settings](experiment.py), positive drive then
negative. The small literal check uses the unhalved intensity on
both arms. It keeps both retry costs. In the large banks integrate
these retries out of the empty probability. Every empty interval
counts, including intervals with no candidate.

For each of 384 empty fractions use √(32/(2N))+10⁻¹² at N=2⁶⁰.
The last term covers numerical rounding under the supplied return,
exposure and proposal laws. Hoeffding and a union bound give an
exception at most 768 exp(−32). The held A,C and angular bounds
use the [separate cost and proportion intervals](../coincidence/forecast.py).
The additional unit-gain A,C copy uses repeated binomial thinning
of failed admissions to sample the same retry law reproducibly.
Calibration error in the physical interpretation is outside those
intervals. In particular the reference fraction, the optical order,
the proposal measure and the timing of the probes all have to be
checked for any new apparatus.
