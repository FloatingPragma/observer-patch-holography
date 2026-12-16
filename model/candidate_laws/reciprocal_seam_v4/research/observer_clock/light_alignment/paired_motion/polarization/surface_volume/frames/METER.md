# What can two moving probes weigh?

**2a · The local detector distinguishes the rest term, the price
per conserved charge and an imbalance between the field and the
holding apparatus.** No stationary charge, fitted pair energy or
spatial momentum enters the inversion.

[Experiment](README.md) · [Meter](meter.py) · [Work](work.py) ·
[Direct occupation tests](test_meter.py) · [Scalar identities](FrameMeter.lean)

## What is the cost of a failed attempt?

Keep one lower in the lowest single-occupation mode of each
[fixed fork](../../fixed_fork/TREE.md). Write M for the positive
terminal bias, J for the trunk price, G for the holding strength,
δ = J−G and b for an additional price per conserved lower.
The fork with singular transfer s has single block, up to a
common term,

    [ −M   s ]
    [  s   M ].

Relative to its occupied lower eigenmode, adding a lower costs
E+δ+b, withdrawing one costs E+δ−b, E = √(M²+s²).
A neutral promotion costs 2E. These statements follow by
diagonalizing the block and retaining the empty and doubly
occupied sectors. The signed frequencies include the independent
zero-price store. The fork ports and the mode encoder are
supplied, and the tilt b is unknown to the reader.

Take a normalized address column v on one rail with first tag,
equal amplitude on the eight frames. Operate a number-preserving
exchange with a store seat r, full for addition and vacant for
removal. For fermion annihilators c on v and a on the store the
exchange is 1−c†c−a†a+c†a+a†c. This is a Hermitian involution.
Record whether the store changed on the active arm, preserving
coherence between all successful destinations. On independent
copies count the successes. For the phase comparison use a
coherent flag. Give the parked arm the success flag. Undo the
exchange after t counts and interfere both arms with the signed
quarter phase. The failed branch remains orthogonal and contributes
half to the chosen exit. Reading a destination in the middle would
alter the experiment.

For either sign the measured frequency is

    (1 + Σⱼ wⱼ sin(t eⱼ))/2,

where wⱼ is the squared projection onto that transferred
configuration and eⱼ its energy relative to the parked arm.
Indeed the interfering overlap is the matrix element of free
evolution between two copies of the unnormalized transferred
column. No conditional normalization is used. The direct test
builds the exchange on all 32 words of two active pairs and a
store, including fermionic signs. It verifies both flags, both
rails and all 24 sine rates for three electric preparations.

## The inverse

At a given s, the available and occupied fractions on B are
(1+M/E)/2 and (1−M/E)/2. They interchange on A. This follows
by taking the diagonal blocks of the two spectral projections.
Inverting all three frame signs interchanges Q and Q†. Both
probes are invariant under this permutation, so their A and B
singular measures agree separately for each probe.

Let W₊ and W₋ be the two first energy moments including failures,
p₊ and p₋ the two success probabilities. At one s the difference
of the signed contributions on B is

    (1+M/E)(E+δ+b)/2 − (1−M/E)(E+δ−b)/2
      = b + M + δ M/E.

The opposite rail reverses the last two terms. Thus for probe j,
write yⱼ for half the B minus A difference of W₊−W₋ and xⱼ
for the same contrast of p₊−p₋. The mean over the two rails of
W₊−W₋ is b. The two remaining equations are

    yⱼ = M + δ xⱼ,      δ = (y₂−y₁)/(x₂−x₁).

They identify M, δ and b as soon as the denominator resolves.
The first probe has amplitude one at 5854 and −1/16 at each
of its neighbours before normalization. The second uses the
sign of the relative Y coordinate within three real moves.
There are 17 and 94 nonzero reports respectively. The turn
symmetry makes the second sum zero. Both are exactly orthogonal
to the constant modes. The observed x values are about .04417
and .46014. Identical probes are a failing control.

Once the bank is connected, Q has precisely the two constant
tag modes at zero. Therefore the minimum individual addition and
vacancy prices above this preparation are M+δ±b. When both are
positive each extra neutral promotion or extra pair costs energy.
A shortened trunk gives negative prices. In that case the
prepared reference is unstable when fork totals can mix.

| Preparation | Inferred M | Inferred δ | Inferred b | Addition | Withdrawal |
| --- | ---: | ---: | ---: | ---: | ---: |
| Balanced | .027765 to .027789 | −.000046 to .000051 | −.000010 to .000010 | .027734 to .027825 | .027733 to .027825 |
| Price per lower | .027765 to .027791 | −.000048 to .000050 | .009249 to .009269 | .036993 to .037083 | .018473 to .018565 |
| One link shorter | .027764 to .027790 | −.083381 to −.083283 | −.000011 to .000010 | −.055601 to −.055509 | −.055600 to −.055508 |

Ranges enclose the separate intervals of both homes. The
shortened control preserves the splitting of the single
sector and reverses the signs of both rest prices. This
distinction is essential when inferring a stable excitation.

## The energy of the meter

The launch itself normally costs much more than the rest
reading. At balance the entire failed-arm contribution to work
on either store setting is

    C = p₋ W₊ + p₊ W₋.

The failed column is either c†c or 1−c†c acting on the filled
reference. Its component orthogonal to the reference is a
particle and a hole with product weights. Its energy splits
additively at δ = 0. The ground component contributes zero.
Consequently total work on the active arm immediately after the
exchange is W₊+C or W₋+C. Balance is required for this work
formula. The signed inversion above also works off balance.

Independently, let P denote the occupied one-body projector,
V = |v⟩⟨v| and r = 1 or 0 the starting store occupation. The
active density after exchange is (I−V)P(I−V)+rV. The terminal
price change on B is M(r−p₋), with opposite sign on A. The
off-diagonal exchange changes by the singular average of s²/E
by tracing against this density. A successful transfer changes
one trunk. A failed transfer can change zero or two, since its
two occupied labels may come from the same fork. The mean trunk
change lies between J p_success and J(p_success+2p₋p₊).
The holding term cancels the trunk on every word at balance.
These bounds avoid choosing a basis for a degenerate singular
space. The replay compares the two complete sums.

For observer 0 on the first B probe, W₊ = .339099 and
C = .324596. The corresponding terminal and mixing terms are
.014502 and .649192. The work totals agree within .000012.
For the second B probe the total falls to .157934. Counting
the energy of the whole launch as the rest price fails both
tests. The flag and coherent controls are supplied as a
degenerate register and external switches. The calculation
accounts for the active arm through loading and the subsequent
free interval. It does not price manufacture of the controller,
erasure of its records or the final inverse operation.

## Error bounds

For |u| ≤ 1.2 put z = sin²(u/2). Differentiate the expansion
of 4 arcsin² √z to get

    u = sin(u) Σₙ₌₁…∞ 4ⁿ zⁿ⁻¹ / (2n binom(2n,n)).

The coefficient starts at one and its successive ratio is
2n/(2n+1). The tail after 24 terms is bounded by z²⁴/(1−z).
Expand the polynomial times sin(u) as a sine series. The
first-moment radius is twice the frequency error times the
coefficient one-norm plus this tail, below .000004884.
The absolute frequency cap is a coarse apparatus hypothesis.
The neutral norm bound 3π/8 and the three declared electric
settings verify it. Frequencies outside this branch could alias.

Each x uses a radius of two frequency errors. Each y and
each b uses two first-moment radii. Intersect the two
intervals for b. On the box of x and y values every denominator
has fixed sign. Each of M, δ and M+δ is a ratio affine in
each variable separately, so its extrema occur at corners.
The work allowance uses twice the first-moment radius plus
twice the frequency radius times 1.2. See the [replay](README.md)
for sample sizes and numerical allowances.
