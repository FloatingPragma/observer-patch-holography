# Who pays when the source misses?

**The source can spend more on missed attempts than on
delivery.** At depth 202 the two neutral tags release
2.794 × 10⁻⁶⁷ on successes and 1.474 × 10⁻⁵ on other
outcomes, per attempt. Filling the spectator ports removes
this loss on the matched preparation. The unit is a radian
per continuing count.

[Balances](source.py) · [Independent occupation replay](occupations.py) ·
[Checks](test_paid.py)

## 2a · Ports and signs

Take the [guide generator](../TRANSFER.md) at zero
momentum, h, with 4n seats. Fill its 2n negative seats
in each charged bank. The remaining momentum blocks
are spectators for the source. Use the lowest positive
line m, the reflected negative line −m and spin up.
Their internal columns are

    uₛ = (w, s Jw)/√2,       s = ±1.

Here w is the positive normalized left singular vector
of I−2S with least singular value, J reverses order and S
shifts down one position. Use the spin-up factor on each.
The [mirror argument](../TRANSFER.md) fixes the relative
sign. The source and receiver can prepare these profiles
using the wiring. This is a global operation.

The charged ports share an electric return at emission.
A successful transfer takes an occupied u₋ from R into
the unoccupied u₊ at L. It costs m on each bank above
its filled reference. Adding a fee μ per lower changes
those two costs to m+μ and m−μ. The total is unchanged.

## 1 · Two tags and the return paths

Each neutral tag has one idle seat of energy zero and
a powered set of seats. Their powered generators are
h and −hᵀ. Start in u₊ and the conjugate of u₋. Denote
the whole prepared vector by A. With g = π/4, turn on
g(V+V†) for one count, with

    V = Σᵢⱼ |idle,idle⟩⟨i,j| ⊗ Lᵢ† Rⱼ.

The symbols in the product create and remove occupied
seats with the ordered signs. The free commutator with
Lᵢ† Rⱼ gives exactly the two tag matrices on the input
indices. Thus the interaction preserves free energy.
X = VA has norm one. In the discharged sector each of
D = 2n+1 occupied seats at L can return to a tag and
each of D empty seats at R can be filled. Orthogonal
tag labels kill the cross terms in VV†, giving D²I on
that sector. Exponentiating in the interaction picture
gives

    A − i sin(Dg) X/D + b V†X,       b = (cos(Dg)−1)/D².

S reads both idle seats with probability sin²(Dg)/D².
The original preparation has probability (1+b)².
Each other powered outcome has probability b². At
depth 202 these three groups have probabilities
.00000304832, .999979185 and .0000177668 respectively.

For each tag the final price list e starts with m,
followed by every negative line twice for spin. If
powered seats i,j return, the tags retain eᵢ+eⱼ.
A changed seat at either end leaves a charge excitation
and a vacancy there. Counting them gives m−eᵢ at L
and m−eⱼ at R, including zero on the unchanged branch.
Every branch totals 2m. Negative final tag prices
account for the large debit. The tags need recharging
before another attempt.

## 1 · Filling the supplies

A separate construction gives each neutral supply the
same filled reference and h as a charged bank. Put one
extra u₊ in A and remove u₋ from B. Couple by

    V = (Σᵢ Lᵢ† Aᵢ)(Σⱼ Bⱼ† Rⱼ).

The two sums have the same form after a common change
to the energy basis. All but one possible move in each
sum are blocked by occupation or by an empty input.
On the initial and transferred vectors V+V† interchanges
them up to a phase. The success rate after t counts is
sin²(gt), exactly one at two counts. Another two counts
return the stocks. Each preparation transfers a net
zero charge. The mean switch work vanishes because
the interaction commutes with the free generator and
starts with zero expectation.

As a control impose a one-sided field increment
Δ = 9/108 during delivery. With r² = g²+Δ²/4, the
two-level rotation gives p = g² sin²(2r)/r² = .99718856.
Disconnecting costs Δp = .08309905 on average. A common
fee μ drops out even here. The site replay enumerates
every signed occupation with four seats per bank and
checks the free change against the switch independently.

## 2a · Price and electric readings

Each source arm on a fresh copy compares the powered
preparation against an idle reference for T counts.
For a filled supply use a matched reference seat for
the extra occupation or vacancy to keep the total fixed.
A quarter-phase comparison gives (1+sin(mT))/2. The
neutral calculation uses [integer minor signs](../audit.py)
to bracket the phase independently of the charged
propagator. It tests the common spectrum assumed in
the design.

On separate admitted copies L or R routes the excess
over a single oriented segment for one count at each
of f = ±1. The reference route leaves the segment
unchanged. The supplied [electric rule](../../../dynamics.py)
gives φ(f) = ((f+q)²−f²)/108. At |q| ≤ 3 the sine
comparison stays on the short branch and
q = 27[φ(1)−φ(−1)]. The switch supplies the increment
on the exposed route. Reversing the route restores the
field. This trial is separate from the recoil.

These balances price the ideal connected Hamiltonians.
Preparation, cooling, copying a classical flag and
resetting the detectors require a controller whose
complete operating cost has no measurement here.
