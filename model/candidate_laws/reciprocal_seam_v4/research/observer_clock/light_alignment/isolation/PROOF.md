# What can seven terminals exclude?

[Experiment](README.md) · [Inference](inverse.py) ·
[Scalar lemmas](Isolation.lean) · [Independent networks](test_isolation.py)

## Hypotheses

Assume one finite connected passive network with symmetric
positive conductances on its links. Allow arbitrarily many
hidden nodes. Measure current in units of one charge and
normalize resistance so that the minimum quadratic energy
of a unit transfer equals the resistance. All energies use
the same calibrated unit and reference. For distinct
terminals i,j assume the price from blank has the form

    Bᵢⱼ = Rᵢⱼ + uᵢ + wⱼ.

Here R is the effective resistance and u,w are nonnegative
costs for the lower and dual respectively. Site dependence
is unrestricted. This class allows a cost for holding a
charge. It requires a common field response, independent
of which pair is purchased. Interactions beyond the
quadratic minimum, negative binding contributions, changes
to the network between purchases and unknown shifts of the
blank can violate the hypotheses.

Use the average P of B and its transpose, m = (u+w)/2
and Pᵢᵢ = 0 by convention. The zero is an algebraic entry.
It requires no preparation with both charges at one holder.

## Eliminate the unknown interior

Holding seven potentials fixed, minimize over all others.
At a hidden node the minimizing potential is the average
of its neighbours weighted by conductance. Substitution
adds cᵢcⱼ/Σc to the link between each two neighbours,
where cᵢ denotes their individual links to the removed
node. Iteration leaves a connected passive network on
the terminals with the same minimum pair prices. Write
Cᵢⱼ for its conductances, Dᵢ for their row sums and L
for its Laplacian. For potentials modulo a constant
let G invert L on currents summing to zero. Then

    Rᵢⱼ = Gᵢᵢ + Gⱼⱼ − 2Gᵢⱼ.

On injecting one unit at i and removing it at j the
highest and lowest potentials occur at i and j, possibly
tied at other sites. This follows from harmonic averaging
at every other terminal and connectivity. Their difference
Rᵢⱼ is at least 1/Dᵢ by summing outgoing currents and at
most 1/Cᵢⱼ if that link is present. For distinct i,j,k,l
the magnitude of

    (Pᵢₗ + Pⱼₖ − Pᵢₖ − Pⱼₗ)/2

is the voltage difference at k,l under this injection.
Every holding price cancels. Its magnitude is at most
Rᵢⱼ. Maximize the lower bound on that magnitude over k,l
to obtain hᵢⱼ. Fail if any h vanishes. We have

    Dᵢ ≤ Uᵢ = Σⱼ≠ᵢ 1/hᵢⱼ.

This step needs no assigned distances or conductances.

## Use two overlapping groups

Choose a centre a and three neighbours including the
target v. Let s put +1 at a and −1/3 at each neighbour.
Every other terminal b is outside this group. This current
vector is used only in arithmetic on the price table.
Form Y = −Ps/2. Up to one common constant the true
network potential V = Gs satisfies

    Vᵢ = Yᵢ − mᵢ sᵢ.

Indeed, extending P by the sum of the two holding prices
at coincident sites would put 2mᵢ on its diagonal. The
zero diagonal precisely accounts for the correction.

Choose the common constant in this identity and let
z be the minimum Y away from a. At every such terminal
V ≥ z, at v the potential is at least z + mᵥ/3 and
at b it equals Yᵦ. The current at a gives

    Vₐ = (1 + Σⱼ Cₐⱼ Vⱼ)/Dₐ ≥ z + 1/Uₐ.

Put εₐᵦ equal to an upper bound on Yᵦ−z. Harmonic
averaging at b gives two separate inequalities by
keeping just one nonnegative term each time.

    Cᵦᵥ mᵥ ≤ 3 Uᵦ εₐᵦ,
    Cᵦₐ / Dᵦ ≤ Uₐ εₐᵦ.

The second limits the fraction of total conductance
from b directly to a after all unobserved sites have
been eliminated. It includes paths through an interior.

Use two groups whose sole common site is v and take
their union as the terminal set. Every site b other
than v lies outside exactly one group. Sum the first
inequality for that choice a(b), count each link out of
v once and use 1/Dᵥ ≤ Rᵥⱼ ≤ Pᵥⱼ. This proves

    mᵥ ≤ (min over j ≠ v of Pᵥⱼ) × Σ over b ≠ v of 3 Uᵦ ε(a(b), b).

Each individual cost is at most twice this bound.
The calculation also works for other neighbour counts
with the factor three replaced by the corresponding
count. In the exact unit screen experiment s is
proportional to the column of the screen Laplacian at a.
Thus Y is constant away from a, so every ε vanishes.
The inference checks this condition on the data. It
does not impose a local Laplacian on rival networks.

The [reader](inverse.py) combines like coefficients
before bounding each contrast and uses exact rational
endpoints throughout. The [Lean file](Isolation.lean)
checks cancellation, the sink correction and the
scalar aggregation after clearing denominators. The
argument above supplies the network reduction and the
connection from the instrument to these inequalities.

## Which hidden paths would violate the bound?

Change the law by joining two identical conducting screens
at corresponding sites with links of the original strength.
Prepare and read only on the first. For a finite network,
start at b and choose each next link in proportion to
its conductance. At the first return to the terminal set,
the probability of reaching a, conditional on reaching a
terminal other than b, is Cᵦₐ/Dᵦ. To see this, put
potential one at a and zero at all other terminals.
The harmonic extension is the probability of first
reaching a. The current into b equals its original
degree times the unconditioned first-return probability.
It also equals Cᵦₐ. Sum over destinations other than b
to obtain the denominator.

Take a,b as the two centres. There is a four-step path
from b to its copy, then to the copy of v, to the copy
of a and back to a. The four departing holders each
have four links. This path alone gives a probability
of 1/256. Conditioning away returns to b can only raise
that lower bound. The argument allows arbitrary
nonnegative terminal prices on the doubled screen.

For an independent calculation use the sum and difference
of the two sheets. In units of one original link the
top response on zero-sum currents is the average of
the original inverse and (L₀+2I)⁻¹, where L₀ is the
original full screen Laplacian with unit links. The
[direct check](test_isolation.py) also solves the full
doubled problem and eliminates every unobserved holder
before checking the current fractions.
