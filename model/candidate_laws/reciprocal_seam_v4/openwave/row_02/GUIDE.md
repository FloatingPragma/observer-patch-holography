# Weighing one negative report by its returns

**With zero incoming field an observer reads a kinetic inertia of
2.0012068 to 2.0012090 sweeps per squared cell.** A second instrument
uses six later returns and gives 2.0011807 to 2.0012363. Changing one
boundary condition gives disjoint readings on both instruments. This
measures motion relative to a prepared guide. The preparation supplies
the charge and the comparison has no electron rest anchor.

[Experiment](guide.py) · [Counts](guide.json) · [Independent replay](test_guide.py) · [Contact rule](../../SPEC.md) · [Neutral dispersion](../transfer/shell.md)

## One binary detector

Use the [2,049 holders](../slice202/guide.json) starting at route index
9,000 of the [Level 202 run](../slice202/threshold.md), radius 13,952,
seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [source check](../slice202/guide_alias.py) binds every address and
priority to the deposited selection and rebuilds all seven local counts
per sweep. With `--mounted`, the reader also rebuilds the guide from the
Level 202 manifest, central route and material arrays on My Passport.
It checks every selected address and priority against the deposited
guide. For a different mount, pass the path to `level202-r13952` as
`archive` in `guide.read(mounted=True, archive=path)`.

Each holder counts continuing reports after release, including
waits. One cell is two successive links. No clock or length conversion to
the laboratory is assumed.

On a fresh copy, holder 1375516541 at guide index 1024 releases one
negative lower among vacancies. Set its index to zero for the formulas.
Orient links to increasing index. For a lower at x the two ends of link j
report opposite readings, with the left report

    Eⱼ = f + 3 [j < x].

Supply fixed exterior divergence −f−3 at the left endpoint 1372060505
and f at the right endpoint 1375009276, zero elsewhere. These sum to
the charge in thirds. This specifies boundary data on the tree. We
have no record of preparing this exterior in the full sphere. The route
comes from the acquired records of observer 0. The releases are
simulated follow-ups.

At the chosen stop the origin and the other holders compare whether the
negative report is back. Count every launch, including every miss. The
first instrument leaves the entire flight alone. The second applies a
calibrated phase exp(iFx) between successive sweeps. It can act on the
sum of link differences from the initial readings, equal to 3x, without
copying a position. This coherent pulse is a supplied intervention.

| f | Inertia from the first return | Inertia from stops 16 through 21 with pulses | Untouched return at sweep 11 |
| ---: | ---: | ---: | ---: |
| 0 | 2.0012068 to 2.0012090 | 2.0011807 to 2.0012363 | .9364670 |
| −1 | 2.0001329 to 2.0001351 | 2.0001067 to 2.0001622 | .0231735 |

## Why the recorded priorities allow this comparison

Write d = (6f+9)/108 for the price increment per link, g = π/4,
w² = g²+d²/4, p = (g sin(w)/w)² and α = asin(√p). The exact one-count
matrix on j,j+1, dropping the price at the origin, is

    exp(−i(jd+d/2+g)) [[c+i b, i√p], [i√p, c−i b]],
    c = cos w,    b = d sin(w)/(2w).

An idle x pays xd. Set θ = arg(c+i b). Strip a diagonal phase on each
side of the active matrix. The costs on the left and right per side are

    (jd+d/2+g−θ)/2,    (jd+d/2+g+θ)/2.

What remains is the symmetric rotation with diagonal √(1−p) and
off-diagonal i√p. Each interior holder participates once on each side.
Its two θ corrections and the two half-link displacements cancel.
The total cost per sweep at x is therefore Fx+2g, F = 7d. Here and below
a pulse of size q replaces F by F−q. The [full replay](guide.py)
exponentiates the original two-site generator and pays every idle phase.

For a **sharp return** we may distribute each holder's total diagonal
cost anywhere within the sweep. To see this, commute all the diagonal
factors to the end. This conjugates each rotation by a diagonal unitary.
Every edge occurs once, so the resulting phase differences can all be
matched by a single diagonal change of basis. Fix the phase at one end
and continue along the path. This basis change commutes with the final
diagonal and cancels in a return at every power. In particular split each
holder's cost equally among its incident contacts and equally before
and after each rotation. The resulting contact matrices are symmetric.

We can reorder these matrices into two alternating sets for this
one detector. Reversing the entire product transposes it and preserves
the return, so first fix the required order of the two contacts at the
origin. Adjacent exchanges of disjoint operations are harmless. Moving
the first contact to last, or the last to first, conjugates the product
and preserves the return whenever that contact misses the origin.
To flip just one ordering between consecutive contacts on the right,
move every contact beyond that junction once around the end of the
list. If the outer of the two comes first, move the outer group in
its original order from first to last. Each next member can commute
to the front because its only possible neighbour outside the group
follows it. In the opposite case move the group back to front in
reverse order. The left side works by reflection. These moves fix
all junctions independently. This proves the return identity even
when priorities differ sharply. It does not reorder the measured
locations of a spreading packet.

In alternating order 2n links suffice on both sides for n sweeps.
The largest stop here needs 44, far short of either end. End prices
therefore drop out. Discard the common 2g phase. The first two return
probabilities are

    r₁ = (1−p)²,    r₂ = [(1−p)² − 2p(1−p) cos F]².

In the second amplitude the two round trips acquire opposite phases.
Both square-root signs enter the [forecast](guide.json). At both
backgrounds only the negative sign survives sweep 3. Sweeps 7, 11
and 22 independently agree with that choice. For f = 0 the forecast
at 11 was .93603 to .93689. Reversing F or adding full turns remains
indistinguishable from these returns. The pulse uses the specified
electric convention to fix its sign and size.

## Which mass does this measure?

When the impulse cancels F, take the spatial phase K per two-link cell.
Multiplying the two alternating rotations gives determinant one and
half-trace 1−p−p cos K. Thus the two phases are ±ω with
ω = 2 asin(√p cos(K/2)) on |K| ≤ π. The cost on the lower branch
above its minimum is ω(0)−ω(K). In the convention that a unit phase is
one unit of action, its quadratic term is K²/(2m) with

    m = 2 cot α = 2 √((1−p)/p).

This is the inertia of the compensated dispersion. The first native
return determines it through the proved reduction. No reading of the
ordinary tilted packet is assumed to be a constant velocity.

For an independent reading, the real return amplitude after compensation
is the mean of cos(nω) over K. The two diagonal entries have equal
integrals by reflection. Expanding the cosine gives the finite sum
Σₖ (−n)ₖ(n)ₖ pᵏ/(k!)², where (a)ₖ is a rising factorial. Equivalently

    aₙ = [Pₙ(x)+Pₙ₋₁(x)]/2,    x = 1−2p,

with P the Legendre polynomials. Substitution of the coefficients or
the Legendre recurrence gives

    (4n²−1)x aₙ = aₙ + (n−1)(2n+1)aₙ₋₁ + (n+1)(2n−1)aₙ₊₁.

Take only the six measured probabilities a₁₆² through a₂₁². Fix the
irrelevant common sign and retain all 32 relative signs. For each,
intersect the four necessary intervals for x obtained at consecutive
centres. Only (+,+,−,−,+,+) survives on either preparation. Convert
by m = 2√((1+x)/(1−x)). This reader receives neither the crossing
probability nor the early returns. Omitting the pulse leaves **no**
surviving sign sequence. Halving g with unchanged labels, routing
and symmetry moves the native first return above .7. The test also
compares complete electric writes on small trees, all 120 orders of
five contacts, longer random paths and direct frequency quadrature.

## Precision and scope

The counts are simulated independent binary trials, 2⁴⁶ per bank.
For up to 64 probabilities use the simultaneous 99% Hoeffding radius
√(log(128/.01)/(2 × 2⁴⁶)) plus 10⁻¹⁰ for numerical rounding.
Propagate both endpoints through each square root. Bound 2p(1−p)
also at its interior maximum. For a forecast use the widths Δα and ΔF.
Two rotations per sweep contribute at most 2n Δα to a probability
error. The earlier phase steps act on supports of radius 2j, contributing
at most n(n−1) ΔF/2 about the midpoint. This uses the pure-state
projector probability bound by the vector norm difference. For the
late ratios take all endpoint combinations and allow 10⁻¹² extra
on x. The margins apply to this numerical replay with ideal pulses.

The native and pulsed comparisons have the same lower inventory
throughout. Adding a common price per lower affects neither. The
response changes with the exterior, and no particle identity or
conversion to an absolute [rest price](../consensus/REFERENCE.md)
follows from it.
