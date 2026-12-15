# What current follows a single transfer?

## An independently readable price

Start from an accepted rest port of the [matched guide](../turning_scale/README.md).
The calculation is conditional on the prepared rest bit.
Keep the other occupied modes. For addition use the first
axis at pitch +π/2. For withdrawal use −π/2. In the compact
formulas s is +1 for addition and −1 for withdrawal. The
local return experiment and this launch use the same free
generator but different preparations.

Let v denote the corresponding local four-seat vector at
the chosen pitch. Let M, B and A₁ be the cap, direct and
axial matrices. Then Mv = sv and the centred generator is

    F = mM + h(B + s A₁),      F² = (m² + 2h²) I = E² I.

[Meter](current.py) exchanges the rest port with v and
reads the rest bit. Accept if the rest stock moved or the
rest vacancy filled. The occupied input at the moving
pitch gives

    P = (I + sF/E)/2,     p = v†Pv = (1+m/E)/2,
    Δ = s Pvv†P/p.

Here Δ is the signed change at that pitch on acceptance.
Addition retains the projection onto the available space.
Removal selects the occupied component. The executable
conditions on the exchanged bit via its correlations
with the four seats. It carries the complementary outcome
with its full probability. [Independent tests](test_local.py)
propagate every occupation word on the two affected pitches
from a separately diagonalized reference.

On the periodic guide, orient the first-axis link by
increasing address. A phase step changes the negative
cosine coefficient and positive sine coefficient of
the displaced route. Differentiating with respect to the
pitch gives h(sin p₁ B + cos p₁ A₁), equal to s h B here.
Equivalently insert an oriented phase on each link.
The derivative pairs the clockwise and anticlockwise
transfer amplitudes with opposite imaginary factors,
the signed occupation current from the continuity equation.
Taking the sign of the transported excess into account
gives the directed reading h tr(B Δ). It is a current
on the declared register, with no length standard in metres.

Since FB+BF = 2hI, compression to P gives PBP = s(h/E)P.
Thus j = tr(B Δ) = h/E and

    m = h (2p−1)/j.

The [Lean derivation](Balance.lean) checks this elimination,
the work identity below and the scalar phase recursion.
It assumes the indicated detector and phase equations.

Read both B signs by choosing uniformly between the two
seats in each sign subspace. At count three, divide the
joint hit intervals by the admission interval. Subtract
the same sign readings on the blank, take their difference
and multiply by two. Use only a neutral gain and these
counts. The seed 1801 repeats the design of the earlier
pilot with a separate calibration for each line. These
readings require the two-coefficient generator and the
declared direction correspondence. They give no independent
determination of the energy convention.

All accepted cases give directed current .226725 to the
shown precision at counts zero, one, three and seven.
Moving all occupied modes by a phase ramp instead gives
excess s vv† at the target, mixing the two energy branches.
The same moving clock can accompany opposite current signs
at one count. This restricts an interpretation of the
[original interference test](../turning_scale/LAW.md).

## Who pays for the refusals?

A single exchange succeeds with probability .788675
after rounding. The successful increase over the rest
price is E−m. On refusal the rest excitation remains.
The disturbed moving background gains E+m. Using
E² = m²+2h², the extra work per attempt is

    p(E−m) + (1−p)(E+m) = 2h²/E,

about .453450 in the replay.

The [six-site control](path.py) was chosen to test payment
after seeing these spacings. One distinct neutral tag moves
on a path with the same normalized difference comparisons
as the [three-site battery](../turning_scale/BATTERY.md).
In units of h its modes 0 through 5 have prices
0, 2−√3, 1, 2, 3 and 2+√3. The prepared tag is mode 5.

Use the active basis of the rest port, v and
u = s(B+s A₁)v/√2. The moving plane is invariant.
On addition two of these three modes are occupied. Follow
the missing column with generator minus the transpose
after dropping a common price. On withdrawal there is
one occupied column. Both descriptions give the matrix

    −h [ 1  0   0  ]
       [ 0  1   √2 ]
       [ 0  √2 −1  ].

The calculation represents the ideal filled input by the
lowest of these three columns. This is the only use of its
eigenbasis in the controller test. It gives the ideal
response conditional on exact preparation. The finite
upper-mode error is handled in the separate detector
experiments.

### Enforcing a closed price comparison

Start with the same positive difference contact between
the first two active ports, conditioned on an equal coherent
sum of all six tag modes. For every distinct nonzero
magnitude ω among pairwise sums of tag gaps, replace
the contact K by

    (K + exp(−iπ H/ω) K exp(iπ H/ω))/2,

where H is the total free generator. Each operation kills
matrix elements at gap ω and preserves those at zero.
It never reinstates a zero entry. The three active prices
in units of h are −√3, −1, √3. Adding 2 puts them on the
path spectrum. Every joint gap is therefore covered by
the 32 settings obtained solely from that path. The
resulting positive contact commutes with H. The phases
are supplied settings of a static coherent average.
They are not elapsed observer counts. Building the
average and its controller has no cost estimate here.

Only three outputs share the initial total price. They pair
the incoming column with tag 5, the rest coordinate with tag
4 and the other moving column with tag 1. In this sector
the surviving contact is the original difference generator
divided by six. Twelve counts give the exchange. Success
pays (√3−1)h. On refusal the tag stays at 5 or drops to 1,
paying zero or 2√3 h. The battery distinguishes those two
outcomes and changes their coherence relative to an
unobserved exchange. It preserves the mean bill. Without
the averaging the delivery probability falls to .4161 and
mean switch work is about .0884 per attempt.

### Reducing failed launches

With z = exp(iπ/3), use a z phase on the delivered subspace
D and on the ready tag subspace R. Both commute with H.
Inside the matched sector each selects one direction. For
a pulse sequence W, apply W, phase D, undo W, phase R and
apply W again. An overall phase is irrelevant. The first
exchange is its own inverse up to phase on this sector.
For subsequent inverses reverse the order and the sign of
the phase settings.

If the starting failure probability is q, the failed
amplitude after this recursion is multiplied by
1 + (z−1)(q+(1−q)z). Since z²−z+1 = 0 and |z−1| = 1,
its magnitude is multiplied by q. Failure therefore cubes.
After three levels the 27 exchanges give ideal failure
about 5.94 × 10⁻¹⁹ and mean work .287476 per attempt.
Using forward phases in the inverse slot leaves about
.115 failure. The tiny ideal probability is beyond the
counting experiment. Persistent detector records, controller
reset and the implementation of the coherent average
remain outside this comparison.
