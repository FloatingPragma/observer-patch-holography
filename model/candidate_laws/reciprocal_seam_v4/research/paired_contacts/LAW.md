# How do the two exchange signs set the spectrum?

Use a [fork](source.py) at each of the 64 addresses. Write e for
far or near and n for the branch. X exchanges the two choices,
Z has signs + and − in the stated order, Y = iXZ. The electric
price on these inputs is D+h Zₑ where D is the mean of the two
sharp bills. Exchanging the branches leaves that bill unchanged.

## Expose the contacts

[Price each comparison](release.py) against idle by g(I−Re U).
A balanced interferometer gives this price as 2g times the
difference-port probability. Use Xₑ and Xₙ for the two local
exchanges. Use three local returns R = Yₑ Zₙ and three directed
returns

    R (P₋ Tⱼ + P₊ Tⱼ†),     P± = (I ± Xₙ)/2.

Each directed return is a Hermitian involution since R swaps
the projectors. For a [chart half turn](../internal_charge/contacts.py)
multiplied by i write Aⱼ. The three Aⱼ square to I and
anticommute. Tⱼ shifts the address by one on the positive spin
port of Aⱼ and back one on its negative port. The same
[ten spin routes](../charged_ring/SPIN.md) travel with every
occupied input, including a stored input. The two selected
routes have price J = g(12−3(1+√5)). The orthogonal eight cost
at least 9 more. These are routes of a fixed material charge.

Use the alternating detector with amplitude proportional to
exp(i(π+p)·x), adding π on each axis. Each component of p
ranges over multiples of π/2 modulo 2π. Relative to the
independently priced centre C = D+8g+J, the generator on
the selected routes has blocks

    H−C = E−g Xₙ + K,                   E = h Zₑ−g Xₑ,
    K = −g Yₑ (Zₙ u−Yₙ L),
    u = Σⱼ(1−cos pⱼ),                  L = Σⱼ Aⱼ sin pⱼ.

Indeed Tⱼ acts as −cos pⱼ−i Aⱼ sin pⱼ. The return with P₋
and P₊ supplies the cosine and sine terms. The three local
comparisons supply the constant. The same expression holds
for a uniform phase on a directed path after adding that phase
to the corresponding pitch.

E and Xₙ commute and both anticommute with K. Thus K changes
both signs together. Its square is g²κ I, where

    κ = u² + Σⱼ sin² pⱼ = 2(Σⱼ aⱼ + Σᵢ<ⱼ aᵢ aⱼ),   aⱼ = 1−cos pⱼ.

Write w = √(g²+h²). The two equal signs of E/w and Xₙ
give the light pair and the opposite signs the heavy pair.
At p = 0 read the four prices directly from E and Xₙ.
At every pitch the two pairs have opposite prices about C,

    d = w−g = h²/(w+g),        b = w+g,
    W² = m²+g²κ,               m ∈ {d,b}.

For an explicit basis let 2α = atan2(g,h). Use (cos α,−sin α)
with the even branch and i(sin α,cos α) with the odd branch.
The restriction has diagonals d,−d and upper right block
−g(u I−i L). Interchanging the branch signs replaces d by b
and L by −L. The [matrix tests](test_identity.py) compare
these columns with the complete 2560-input generator at every
pitch on a colour, upper and lower. The same orbital bound
applies outside the selected spin pair since the chart turns
preserve the route price. In the ordinary preparation
κ ≤ 36 and √(b²+36g²) < 5. Even the lowest unused route
therefore lies more than 4 above C.

The only minimum of κ is the alternating input. For an axial
phase θ, κ = 2(1−cos θ). The response of W at the minimum
has second derivative g²/m for m positive. This defines the
inverse inertia measured by a weak twist of the chart. The
neutral upper has d = 0, with a linear small-phase response.
Both charged and neutral inputs have the same coefficient
in W². There is no continuum or spacetime claim here.

## Which choices matter?

If the second exchange instead has positive gain t, the
two ordinary half splittings are |w−t| and w+t about the
correspondingly shifted centre. Requiring a zero neutral
line fixes t = g within this family. For fixed gain the
single electric step then sets both charged lines. The
identities bd = h² and b−d = 2g allow a separate test.

Within products of two traceless Hermitian involutions,
anticommutation with E for every h requires the first
factor to anticommute with X and Z. It is ±Y. The second
must anticommute with Xₙ, hence lies in its Y,Z plane.
Taking Z chooses a basis about Xₙ. These restrictions use
the desired algebra as a construction choice. Using Xₑ,
dropping Zₙ or detuning the second gain by one percent
fails the ordinary clock comparison with its fixed reference.
Removing spin steering ties every axial clock report, but
fails the [spin test](READINGS.md).

## Which preparation sets the lower bound?

Use the [alternating order](../charged_ring/SPIN.md) independently
for each material input. Fill both negative pairs at each
pitch. At a neutral zero choose the two resting slots obtained
as h approaches zero from above. Leave the opposite two
available. Supply enough storage slots for the changes under
test. Their spins have the same price J. The quantity compared
is excess work against ordinary loading, measured for each
input with its matched pair of stores and four neutral signs.
This subtraction matters. It is a choice of reference for
transfers between guide and store.

Make two [controlled comparisons](identity.py) on the guide,
leaving the store idle. The material command exposes the sum of
the twelve booked port generators at angle π/2. Their
[exact sum](../../charts.py) is diag(4,4,4,−6,−6).
The exponential preserves charge throughout and reads
+ on all three colours, − on upper and lower. Supplying
the simultaneous sum avoids an intermediate rotation between
charges. The [route command](../charged_ring/spin.py) compares
orthogonal half turns in opposite orders. It gives −I on
each occupied route. The two commands act on different
registers. Repeating any of the three half turns twice on
the respective registers gives the same final signs. The
observer reads each sign by interference with idle. Merely
applying a global phase to an isolated input gives no reading.

Let c be the net number of colour inputs, u the net number
of uppers and l the net number of lowers relative to filling.
Removals contribute negative integers. Multiplying the signs
on occupied slots, or taking their determinant, gives the
three commuting records

    Q = c−3l,     B = (−1)^(u+l),     S = (−1)^(c+u+l).

Requiring Q = −3 and B = S = −1 makes c even. Since
c = 3(l−1), l is odd. [Lean](Reading.lean) checks this for
arbitrary signed counts. Any such change includes at least
one lower addition or removal. In the free occupied spectrum
each of these costs at least d for the lower. All other
additions and removals cost at least zero. One added lower
at the positive stationary port attains d. This proves the
minimum over the joint record class, including unobserved
neutral changes. The same proof applies to the opposite cut
by reversing the net changes. Since the three comparisons
and the free energy commute, a superposition or mixture
has mean excess at least d times its probability of passing
the joint test. This bound uses independent guides, their
specified filling and the available detector commands.
Interactions or other order sectors need their own bound.

## How much of the v4 release is preserved?

On a second tree put the lower on the inlet or its first
extension and the upper on either of the next two positions.
The two disjoint swaps and the electric bills are the
[v4 matching](../../dynamics.py) on this orbit up to a common
field price. The six additional comparisons give the same
matrix as on the fork after subtracting the common field.
The terminal branch current distinguishes them. It is zero
on the upper contact and follows the branch on the fork.

For a general [matching](matching.py) take the first active
swap with Y phase, oriented by decreasing stock label,
and the sign of the second ordered pair for Z. A fixed
orbit has sign +. Use the second swap for Xₙ, or identity
when absent. The path price uses the Hermitian part even on
fixed orbits. At alternating pitch Tⱼ = −I, so the three
local and three directed terms cancel apart from 6g I.
The sector is invariant at every change of matching.
Removing that measured phase at each count recovers the
native unitary on every input, including a quantum reference.
The [control](test_source.py) retains all five held field
prices in the cell experiment. It checks every input column
on two trees. On the 0,16,12 path, initial lowers and colours
(5,1,1) with fields (−2,−1), the receiver at 12 reads
.82966497 after four counts. At pitch (π/2,0,0) it reads
.55644198 instead.

On the fork the two branches exchange with probability 1/2
at the first count on the alternating input. Native v4
with the two terminal contacts first cannot switch branches
at that count. At count three it leaves probability .124924
at the hub, which the four-seat guide excludes. Booking the
endpoint swaps is a changed law. The matching proof gives
no identification of those two releases.
