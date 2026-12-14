# Which signal turns with the spatial chart?

The [one-cell census](../../../reciprocal_seam/openwave/premises/spin_and_exchange/README.md)
excludes the native weak levels as a fixed-charge spatial doublet.
Their two code charges differ and their three analyser directions
rotate in the conjugate representation. The construction below
changes the detector and the route alphabet. It leaves the original
charge reader on the lower.

## Test the scalar alternative first

On the rim alone a booked exchange of antipodal packets gives −1
in alternating order. A single stationary packet gives the same
half-turn sign. A complete orbit returns +1. For a scalar with
one amplitude per holder any unitary implementing a permutation
of the sharp positions is a permutation times diagonal phases.
If it preserves the real nonzero hopping on the connected ring,
neighbouring phases must agree. Two commuting permutations therefore
have commuting lifts even after changing their common phases.

A changed sign on one closing edge permits anticommuting lifts of
a reflection and a translation by six. It makes the amplitude
antiperiodic. The pitch π is lost. The [control](test_spin.py)
measures a gap above .81 in place of 2/324. Neither scalar experiment
establishes a spin response for the sharp charge.

## Five frames with two routes each

The [v4 port maps](../../charts.py) have fifteen nonidentity
involutions. Each commutes with two others among the fifteen. The
five triples are orthogonal half-turn frames. A port map permutes
them by conjugation. Each occupied position, including the stores,
gets five frame labels and two coherent routes per label. Both
routes contain one lower of charge −3 in thirds. A route comparison
moves no charge across the outer cut.

For the signed word with port permutation p and native matrix U
use the frame permutation times the weak two-by-two block of U
as a route interferometer. This is a declared equal-charge
implementation of those coefficients. Acting directly on the
native weak levels fails the [charge and character tests](test_spin.py).
No source-owned implementation of the added interferometer is assumed.

Let Tᵢ be this unitary for vertex command i and S their sum over
twelve vertices. Opposite vertices give adjoints. Let C project
onto a constant frame. The [exact calculation](exact.py) uses the
parent cyclotomic pulse matrices and verifies

    λ = −3(1+√5),    μ = 3(√5−1),
    P = (2I−S)(I−C)/(2−λ),
    P² = P,    tr P = 2,    PC = 0,
    S = λP + 2(I−P−C) + μC.

All generators preserve P. Its first two-by-two diagonal block
is I/5. Hence the projection of the two first-frame inputs,
rescaled by √5, gives an orthonormal code. To prepare it, reject
the constant frame and interfere idle with the twelve commands.
The successful amplitude is (I−S/2)(I−C)/7. Idle has weight 1/7
and each command has weight 1/14 with opposite phase. Projection
onto the initial control gives this linear combination. Success
has probability .13987963 on either first-frame input or any
coherent superposition. Retain the other outcomes as refusals.
Admitted code rotations and mode preparation are supplied settings.

### Does the doublet sit at the lowest price?

At each occupied position include g times the sum over vertex
commands of I + (Tᵢ+Tᵢ†)/2, with g the same exchange gain.
Each term can be priced by twice g times the probability of the
sum flag in a balanced comparison with idle. The plus sign is a
choice of law. Each selected lower pays g(12+λ) = 1.79997242,
including in the stores. The next route costs g(2−λ) more, above
the entire orbital width. Thus the unused routes do not leave
a cheaper way to add a lower at fixed store occupancy in the
alternating sector. With the opposite reference sign the constant
frame wins and carries the wrong doublet. Omitting the price leaves
ten equal routes.

### How do the holders check the axes?

Write Yᵢ for the compressed two-by-two turn and Rᵢ for the native
three-level rotation. Form three matrices by weighting Yᵢ−Yᵢ†
by the three axial entries of Rᵢ−Rᵢᵀ and summing over i.
The [exact check](exact.py) gives traceless matrices of equal
nonzero squared trace norm, pairwise orthogonal. Conjugation by each
Yᵢ rotates that basis by Rᵢ. The 36 identities propagate to every
word by composition.

Independently, holders align their Bloch axes using vertex commands
0 and 1. The [probability test](test_spin.py) sends all twelve
directions through each of the 120 signed words. For input u,
analyser v and decoded rotation R, plus has probability
(1 + v·Ru)/2. A held path reference distinguishes opposite lifts
of the same map. Two repetitions of either lift of the same
half turn give −I. Five default vertex commands give +I. The
other lift of that vertex gives −I in five. The displayed port
permutation alone cannot specify a turn history.

## Prepare exchange without assigning a sign to a swap

Work with one lower per track and a common ordered list of orthogonal
modes. For k−1 tracks already alternating on the first k−1 inputs,
place a fresh track on input k−1, numbering from zero. A common
Fourier mixer on k inputs has entries

    Uⱼₗ = exp(2πi j l/k)/√k.

The old tracks occupy all but one output h. Their amplitude there
is the minor deleting row h and the last column. By unitarity
this is (−1)^(h+k−1) det(U) times the conjugate of U at that row
and column. If the fresh track reaches j the product contains
the phase exp(−2πi(j−h)/k). The remaining sign depends only on h.

Into a coherent counter add each port index times its load modulo
k, subtract the sum of indices and read only d = j−h modulo k.
Increment the counter without copying the individual loads.
Shift the fresh track's modes back by d. It reaches h. The phase
depending on d is common to the branch and the minor signs assemble
the alternating k-track order. Each outcome has probability 1/k.
All outcomes are used. The identities also hold in the presence
of a common untouched reference.

The [replay](fusion.py) covers k from 2 through 14. The
[independent test](test_fusion.py) retains every placement through
six tracks. Copying h as well reduces the final step's fidelity
to 1/14. An idle mixer gives the same fidelity at that step.
This preparation requires coherent mode rotations with the electric
records, an aggregate counter and addressable control of the fresh
track. It establishes a selected sector. It supplies no rule
forbidding a different order elsewhere.

For comparison, [seven scalar tracks](orders.py) use the
[separation test](../filled_arms/PREPARATION.md). Six neighbouring
contacts per pass and 224 passes give one success in 5040 to the
reported precision. The exact enumeration of 96 balanced contacts
plus 96 times .000015 bounds the contraction by .081 per sixteen
passes. The [Taylor check](test_orders.py) bounds the contact
perturbation. The conditional distance is at most √5040 · .081¹⁴.
The modular counter avoids those repeated attempts for ideal mixers.

## Read the signs on the charged system

The [fourteen-track comparison](spin.py) fills both directions
of each of the six negative lines. The reference has two more
lowers parked. Operations on the rim leave the stores untouched.
Every filled doublet contributes determinant one under a common
chart turn. The added signal or the unpaired input left by removal
therefore gives −1 for two identical half turns, or for comparing
opposite orders of orthogonal half turns. The filled reference
gives +1. The [scale](SCALE.md) prices these same inputs.

For exchange put both parked inputs into orthogonal upper packets.
One is an equal coherent sum over the six upper pitches with the
upper parity amplitudes in phase. The other is its translation by
six. Translation exchanges them, and the twelve occupied spectators
contribute determinant one. The aligned pair gives −1 against idle,
the orthogonal spin pair gives zero. The [independent occupation
test](test_orders.py) also checks the seam crossing sign on the
scalar sector. A sign from translating a single orbital cannot
replace the two chart comparisons.

The spin result concerns the declared port maps. An identification
of these turns with rotations reconstructed from free macroscopic
motion, and a dynamical reason to select the same exchange sector
on arbitrary incoming stocks, require further evidence.
