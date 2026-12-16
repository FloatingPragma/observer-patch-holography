# How do the work and position bounds follow?

[Experiment](README.md) · [Controller](reference.py) ·
[Scalar comparison](localization.py) · [Full field](comparison.py) ·
[Independent small checks](test_return.py)

## Two ways to calibrate the return

Use the [unit electric network](../blank/README.md)
with c = 9χ = 1/12. For a park z let uᵢ be the minimum
unit flow from i to z. The static price is c‖uᵢ‖².
Choose probabilities p on the mobile addresses, and write
m = Σ pᵢuᵢ. The voltage φᵢ relative to z for this mean
flow is ⟨m,uᵢ⟩ by summing the gradient against the unit
source. Its weighted mean is ‖m‖². Set the address
controller to B+c(mean φ−2φᵢ) with B = 2. All its
settings are nonnegative. Subtract B from the total.

    Wᵢ = c‖uᵢ−m‖² = Σⱼ pⱼ Vᵢⱼ − (Σⱼₖ pⱼ pₖ Vⱼₖ)/2.

Indeed Vᵢⱼ = c‖uᵢ−uⱼ‖² is the price between two entire
charges, with zero diagonal. Expand both squares.
Changing the park adds the same flow to every u and to m.
The second formula offers a calibration using whole pairs
alone. The mean is a calculation on records. No fraction
of a charged word is required.

Solve the grounded network, round potentials in units of
2⁻⁴⁴ and sum the absolute current residuals exactly at
all ungrounded sites. Each inverse entry is nonnegative
and bounded by the maximum path length D to the park.
A unit source has its maximum voltage at the source by
the maximum principle, and a single shortest path costs
at most D. Thus D times the residual sum bounds each
voltage error. Allow three times this error times c,
plus half a controller bin of 1/(108 × 2²⁶). The total
is below 5.21 × 10⁻⁹.

Freeze all settings before computing [integer witnesses](../mobile/purchases.py)
for each pair. The two paid intervals at any address
fit inside a common width of 1.41 × 10⁻¹⁰. Let p be the
recorded volume weights. The [determinant error](../bearings/VOLUME.md)
is at most 10⁻¹¹ per retained triangle. Twice the summed
error divided by the recorded determinant sum bounds the
change in normalized weights in one-norm by .00006726.
From the first formula, max V ≤ 4 max W < 2.6. In the
second formula the first average changes by at most
half the price range times the one-norm change. The
product law has at most twice that one-norm change.
Together the terms cost at most 2.6 times the change.
Expand both ends of all site intervals by .0002, covering
this effect and both controller roundings.

## Include every occupation

Let H be the [joined generator](../joined/FIELD.md) above
B with W included. On the vector of component norms,
the reverse triangle inequality bounds its hopping plus
static form below by the form of

    M = diag(W lower) + g L,     g = π/4,

where L is the mobile graph Laplacian. This holds for
arbitrary unitary rotations and displacements. Keep the
occupation price N in full. Minimize each diagonal over
the three references. Use g ≥ .785398 and a positive
vector v from a shifted solve. Integer division bounds
every (Mv)ᵢ/vᵢ below by .147288. This bounds the minimum
by the positive ground vector of the connected scalar
problem, or by diagonal scaling of the row sums.

Subtract .187. On the excited complement the remaining
operator dominates N−.040 because M ≥ .147. Each
frequency exceeds .05. Use the [inverse bound](../blank/BOUND.md)
with cut .040 on that complement, retaining the actual
vacuum hopping, static diagonal and both orientations
of every rotation. The [square check](../joined/FIELD.md)
leaves a margin .00008 with row remainder below .000004
and occupation tail below 4 × 10⁻¹². Allow .000060 for
direction error on each spectral endpoint. This gives
the floor .18694. A positive surcharge preserves it.

Use the proposed vacuum column with equal observer
weights. Its five [matching frequencies](../joined/RECORDS.md)
give .07541664 for hopping, .03371911 after cancelling
the transverse writes. The largest input probability
is at 1430. The seven sites have total input probability
below .000002. These are preparation properties.
Add the upper static mean and direction allowance
to get U. A spectral measure of mean at most U and
minimum at least L gives success at least (h−U)/(h−L)
at credit h > U by bounding the refused weight.

With writes cancelled the vacuum decouples. The same
square check on the rotating Laplacian gives .16994
with W and .02714 when every static payment is cancelled.
In the latter case use a margin .000015 at .0272.
The row error is below .000003. Separate vacuum columns
give upper bounds .027290 and .027296 without and with
the seven increments. Compare the [full-write bounds](../joined/README.md)
of .0281401 to .0321032 and the raised floor .03684.
Subtract opposite endpoints to obtain the two disjoint
intervals in the [comparison](README.md). These are
bounds on the stated numerical inputs. The floating
mode solve, reduction and trial arithmetic have no
interval enclosure.

## Where could any paid charge be found?

Let P project to H ≤ h = .218, A to the seven addresses.
The largest position probability is ‖AP‖² = ‖APA‖.
For s > 0, spectral calculus gives P ≤ exp(−s(H−h)).
Expand this exponential in the bounded off-diagonal
hops. Between hops the diagonal at i contracts by at
least the decay from W lower and g times the degree,
since N is nonnegative. Each hop has norm g. Taking
norms path by path therefore bounds each block by the
corresponding positive scalar entry of exp(−s(M−h)).
This expansion converges in the bounded perturbation
of the diagonal semigroup. The same bound holds on
adding the seven increments. The norm on A is at most
the largest compressed scalar row sum by symmetry.

For x ≥ −.218 the following polynomial majorizes
exp(−x/8).

    q(x) = 1−x/8+x²/64 = [49+2(3−x)+(3−x)²]/64.

For x ≥ 0 integrate the upper bound 1 on exp(−x/8)
twice with the appropriate derivative factors. For
negative x the second derivative on the intervening
interval is below 2/64. Raise the positive majorant to
power 360 by scalar functional calculus. With X = M−h,
3I−X has nonnegative entries. Use .78539816 for the
diagonal subtraction and .78539817 for the adjacency
coefficient. Iterate the shifted polynomial on the
indicator of A, rounding each nonnegative product up
in units of 10⁻⁸. The largest resulting entry on A is
.02064575. Here s = 45 is a comparison parameter.
No observer needs to read a heat evolution or a global
time.

## Follow one marked input

In each [total energy sector](../interchange/WORK.md)
the unnormalized acceptance from the vacuum trial f
is Pf, with squared norm p. Its overlap with f equals
p. After settling that flag, bring the available total
to at least 512 before the held measurement. This
makes every held vacuum affordable. The joint probability
of purchase and a vacuum mark is at least p² by projection
onto the subspace containing f. Keep every other outcome.

For a marked arrival use the [one-count proof](../joined/RELEASE.md)
with centre g times the degree plus the local static price.
The static range including the seven increments is
narrower than g. Degrees lie between one and three,
so the centred vacuum spectrum stays within ±6g.
Add the largest neighbouring price difference divided
by g to each adjacent degree difference in the fourth
moment. This term is below .139 including both interval
allowances and the surcharge. The resulting ratio is
below 7.573. Use 2.671 for the largest held price in
the reserve bound. The conditional neighbour probability
exceeds .00455. Multiply by the purchase bound squared.
After the second vacuum mark remove the controller
and use the [held junction test](../joined/probe.py).
Its reserve estimate holds for every terminal vacuum
and transported input. No bound from a .034 unmarked
input is applied to an unmarked .218 purchase.

## Compare the energy on separate copies

At the same release setting use the [independent energy reader](../joined/RECORDS.md)
on accepted copies before any flight. Add a separate
address measurement of W including any surcharge. For
the actual rounded settings this price comes from the
whole-charge field witnesses plus the applied adjustment.
Its standard deviation is at most .671/2. For the other
36 settings use h = .218 and ‖Nψ‖ ≤ h+√((6g+.671)h)
since the sum of hopping and static prices lies between
zero and 6g+.671. The replay uses the computed upper
endpoint below .671. For tolerance .003 the median
bound takes fewer than 225 billion accepted copies
with failure probability below .00338.

Use 15819 separate acceptances for the register. Its
reading above B lies in [0,.218]. Hoeffding gives
failure below .005 at the same tolerance. Compare
the two means within .006 plus two register bins and
the static witness width. An extra price invisible to
the field and sign readings could violate this test.
These are sufficient sample counts under the declared
ideal calibration. No such ensemble was collected.
