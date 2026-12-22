# Does a change of relative sign survive a closed journey?

**Yes, for both upper superpositions.** The two launches have the same
initial intensities. After the return, observer 6 can tell them apart.
With a lower level as a reference, 6 also distinguishes the two orders
of traversal. The ordinary clock operations predict that difference.

[Native probabilities and prediction](relative.py) · [All 120
distributions](relative.json) · [Polarization survey](AXES.md) ·
[Axial rotation](../ROTATION.md)

## 2a · Compare the sign at fixed launch intensities

Use the [same L0 preparation and cancellation](AXES.md) at 0 and 6.
Replace the two preparation holds by a specified input at 0. Repeat
for a double and for a vacancy. Keep the opposite at 13 until its
approach along 13→12→11→16→6. In separate trials compare

* a local reading with no intervening travel,
* ten ready replies at 0 with 1 waiting,
* 0→1→2→3→4→0 with a hold before every move,
* the reversed circuit, again with a hold before every move,
* the forward circuit with 1 waiting instead of agreeing on the first hold.

Each circuit has ten ready replies for the successive holders, with
each departure and arrival identified on the two contact records.
On both fully compensated circuits each of 0 through 4 counts four
local ticks before analysis, with the same sequence of five unit
debits interleaved with zero costs on the traveller. On the waiting
control 1 loses one tick. There is no comparison of elapsed time
between disjoint homes.

Prepare $(e_3\pm e_4)/\sqrt 2$. Both launches give native tag
probabilities $(1/4,0,0,1/4,1/2)$ if analysed immediately in the
basis at 0. This characterizes the supplied preparations on separate
copies. It requires no measurement on the departing hand. After
travel, hold three times at 0 against the chosen neighbour, as in
the survey, then cancel. The table gives both probabilities of tag
4 at 6 for the double.

| Analysis neighbour | Local, rest or either compensated circuit | First partner waits |
|---|---|---|
| 1 | .095336, .904664 | .104449, .895551 |
| 4 | .668634, .331366 | .694074, .305926 |
| 6 | .868343, .131657 | .931884, .068116 |

These are coherent superpositions of **hand levels**. The proposals
select definite contacts. Superposing two different offers would
require another instrument. Nor is equality of native tag intensities
equality of projections on all three reconstructed axes. Three independent
projections fix the polarization.

## 2a · Give the upper component a lower reference

Without analysis holds prepare $(e_0\pm i e_3)/\sqrt2$,
$(e_1\pm e_3)/\sqrt2$ or $(e_2\pm e_3)/\sqrt2$. Within each pair the
initial native intensities agree, as do all projections that preserve
the two blocks. At 6 record $p_0-p_3$ on each launch. Subtract the
minus result from the plus result. This difference lies in $[-2,2]$.
Here are all the order comparisons.

| Load at 0 | Lower level | Ten replies at rest | Forward | Reverse |
|---|---|---:|---:|---:|
| Double | 0 | −.994063 | −1.001991 | −1.003416 |
| Double | 1 | .182601 | .213946 | .216526 |
| Double | 2 | −.151935 | −.130197 | −.134843 |
| Vacancy | 0 | −.846957 | −.866574 | −.869282 |
| Vacancy | 1 | .019751 | −.011688 | −.012489 |
| Vacancy | 2 | .132253 | .118982 | .126597 |

## 1 · The prediction from the clock

A ready answer on the travelling hand gives the diagonal factor
$F_{aa}=\exp[\beta(1/2-i)g_a]$ up to a common scalar, with
$g=(0,1,1,\gamma,\gamma)$ from the [rule](../../candidate.py).
Call the hold turn on one contact $U$. The move acts by its inverse.
These are first crossings with blank links. The combined conditional
map on the hand is therefore

$$
K=U^\dagger F U F.
$$

In the upper block $F$ is scalar, so every $K$ has exactly the same
effect as two ready replies at rest. This holds for any upper input.
In the lower block $F$ can mix the eigendirections of a turn.
Reversing the circuit reverses the product of the five $K$ matrices.
Replacing the three lower energies by their mean in the prediction
removes every order difference. That replacement is an analytic
control. The experiments retain the original levels.

At the final contact the opposite hand is entirely upper. The strict
operation gives a relative minus on the upper block of the traveller.
Apply that sign, the final ready factor and the moving turn, normalize
and sum over the work outcomes in the basis of 6. This predicts all
120 five-tag distributions to absolute error below $10^{-11}$.
The calculation also sums the complete native terminal instrument
and independently replays the work branches through settlement.

The calculations condition on specified settings and answers. The
log base ten weights of one compatible ordering through terminal
readiness range from −45.31 to −11.93. The two input signs have
equal selection probability on a given route. The two routes can
have different selection probabilities. No sampling precision is
claimed for these rare histories.

**Scope for OW-03, 06 and 07.** A calibrated relative sign is visible.
The reference itself evolves. The order effect needs no extra rotation
of the upper block. A common scalar sign is invisible, and no operation
here identifies a full turn in space or a coherent exchange of two
identical particles. The [turn result](../TURN_WORDS.md) keeps its
original domain.

## 2b · Can the width of the path detect the same thing?

**No, up to the first cancellation.** Take the same two non-single
loads in a background of singles. Observe arbitrary finite prefixes
of the free process, retaining the home, work, clock, travel and
other detector records. At cancellation discard just the two phase
tags and stop. Any width formed from this record has exactly the same
distribution under either of the following changes.

1. With a purely upper traveller, change its initial orientation
   or add arbitrary unitary rotations confined to that doublet as
   it travels.
2. With a mixed traveller, change the relative phase between the
   lower triplet and the upper doublet at launch.

This statement concerns the native offers with the same other
preparations. It also holds with stopping rules based on the retained
reports. The [settled comparison](../SECTORS.md) concerns a different
domain.

To prove it, match prefixes with the same record and follow the
hand of the non-single load. Ready and wait filters are scalar on
the upper block and preserve both blocks. The same is true of link
phases. All turns preserve the two blocks. Face and reserve events
have no phase detector. At a hold the partner receives its own turn.
On a move to a single the hands exchange, so the only hand measured
at the newly single site came from the **previous single**. Its
distribution and outgoing hand agree in the two histories. Thus
the traveller keeps the stated freedom and all other hands and
reported prices continue to agree. This argument also covers a
refusal. The classical proposal and branch tests use identical data.
Induction gives equality of the prefix probabilities.

On cancellation the joint sign and the work meters preserve both
blocks. The work meters are scalar on the upper block. Summing both
terminal phase tags therefore leaves every joint work probability
unchanged. Keeping a tag breaks the argument, as the measurements
above show. Later records after such a read are outside the proof.

As a local check, `width_check()` forms effects on both hands for
each of the three ports, either endpoint, each sign, both settings
and an odd or strict encounter at reserve 8.5 on blank links.
For each retained outcome, the mixed block of the effect vanishes
and its upper block equals identity on the traveller times an
operator on the partner. All 552 checks agree within $10^{-12}$.
In each strict case some resolved phase outcome violates the test.
This verifies sensitivity with the very same contacts. The induction
uses the rule for all allowed prices and link values.

There is a separate width ambiguity for [two moving spare
halves](../../geometry/CLOCK.md). Away from the centre, projecting
the [two moment tensors](../../geometry/ball.py) perpendicular to
$P$ removes the term proportional to $PP^\mathsf T$. Both normalized
transverse traces are $2-b|D|^2$, since $P\cdot D=0$. Those widths
alone cannot decide whether to subtract the radial mean. This is
a different preparation from the signed pair.
