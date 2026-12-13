# Can a stationary mode keep the middle closed?

**After an observed split, one more sweep can restore a compact colour
signal. Every preparation must sometimes show a gap on the broader
readers, even allowing coherent rearrangement and reassembly.** On the free release a vacancy between
five occupied reports on either side has long-run frequency at least 1/27,991.
A separate detector using only electric records has frequency at least 1/7,771.
Monitoring instead until first success gives a finite mean wait for either
question. The same argument raises the conserved duration price above the
instantaneous floor for both compact and separated preparations.

[Calculation](rank_gap.py) · [Predicted readings](rank_gap.json) · [Checks](test_rank_gap.py) · [First central split](first_gap.md)

## What the twelve holders compare

Use the [same signed release](escape.md#one-launch-and-one-release) on the
path from 1557806156 to 1557806862, keeping both openings and the companion
mobile. Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
supplies the wiring and priorities. These are simulated follow-ups with fixed
zero exterior, parked faces and aligned continuing records including waits.
One sweep takes four such counts. At a sweep boundary compare the reports in
path order.

* **Electric gap.** Difference adjacent electric readings to obtain charge.
  Between the fourth and fifth nonzero charges require at least one zero.
  An upper as well as a vacancy can provide it.
* **Vacancy gap.** Between the fifth and sixth occupied reports require at
  least one vacancy. Both groups may carry charge.

For the electric gap the four charges on each side are either three colours
and one lower, making each group neutral, or the cut through the gap has
magnitude four in thirds. In the latter case the squared cut sum Q is at
least **52**. Above the [base cost of 12](escape.md#the-price-that-the-observers-can-certify),
add 16 after charge four, at least 16 for the gap, and at least 8 because
either the first or last three charges are all colours. The bound is attained.

On fresh unmeasured flights from the original six columns, the simulated
lower bounds below apply to every launch superposition and mixture.

| Terminal report | Count 12 | Count 20 |
|---|---:|---:|
| Electric gap | .1765 | .3778 |
| Electric gap with both sides neutral | .0292 | .0575 |
| Both sides neutral and an actual vacancy in that gap | .0070 | .0408 |
| Electric gap with charged sides | .0500 | .1040 |
| Vacancy gap between fives | .0311 | .2259 |

The minima need not occur on the same input. The
[36 binary frequencies](escape.md#how-36-binary-frequencies-suffice) per
comparison use units of 10⁻⁸. Integer minors certify the table for those
banks. With total error ε per frequency including rounding and calibration,
subtract 16ε from each bound. No attained accuracy is assumed.

## Two local determinants, then one more chance to meet

Require the balanced electric gap with at least one actual vacancy.
The first three and last three positive reports belong to the two
different groups. Test each triple for the [alternating colour
signal](escape.md#the-price-that-the-observers-can-certify), preserving
the six permutations within each team. Include every gap location, any
additional uppers between the groups and all placements of the remaining
vacancy. The squared electric sum Q separates the following possibilities.

| Both determinants pass | Distinct arrangements | Count 12 per million | Count 20 per million |
|---|---:|---:|---:|
| All electric costs | 9,504 | >3,558 | >19,412 |
| Q = 12 | 180 | >36 | >226 |
| 12 < Q ≤ 55 | 9,324 | >3,506 | >19,137 |

Each minimum uses the rounded 36-frequency bank. These groupings concern
electric cost only. On these wider gaps the middle exchange need not be
even, so Q = 12 alone does not certify the fourth-matching minimum.

At count 20 retain **only the binary flag** for the last row. Keep all
other alternatives coherent, including the electric writes, and continue
each passing trial to 24. Close the electric gap by requiring the fourth
and fifth charged reports to be adjacent. For the stronger test also
require all six positives within nine consecutive holders, the third and
fourth positives adjacent and the [octet signal](octet.md#where-the-three-bits-come-from)
on both teams.

| Count 24 report | Per million original launches | Given the flag |
|---|---:|---:|
| Gap closed | >8,534 | >.418 |
| Also compact with the common eight-level answer | >177 | >.0089 |

The joint rates use the same 36 settings. For each conditional bound r
the integer test verifies that the joint rate minus r times the flag
rate exceeds 10⁻⁶ before dividing, uniformly on the six inputs. An
absolute error ε on each frequency costs less than 16(1+r) ε here.
Both ratios survive ε = 3 × 10⁻⁸. The unconditional rates still require
the separate 16ε allowance.

**Why this tests reassembly.** The octet answer is impossible immediately
on the flag. Moving colours past different charges preserves their order,
and comparisons within either team leave its determinant intact. The
recovered answer requires a contact between positive ranks three and four.
There can be at most one such contact during this sweep. After it, exactly
three positives lie on either side of that link, since no visit to it
remains. Another meeting to its left would need four positives on that
side, and likewise on the right. This argument restricts contributing
terms without observing a path. In the control replace only this particular
colour rotation by the identity. The gap can still close on over 8,476
per million original attempts in the rounded bank. The octet rate is
exactly zero. The recovery is therefore a fresh signal after an observed
split. It cannot by itself certify uninterrupted survival of a bound body.

**What a conserved separation price would have to satisfy.** For any
signed launch x let y be its normalized coherent flag output at count 20.
The [price overlap proof](first_gap.md#could-a-conserved-price-completely-separate-the-splits)
now uses five sweeps and p > .01913 even with 3 × 10⁻⁸ error per frequency.
For any conserved price J, if x lies entirely below a proposed threshold,
y must retain **over 1.913%** of its probability below that threshold.
If the whole six-column span is below it, the trace bound also gives
more than 39 per million on at least one of the 9,324 individual higher
determinant preparations. And even allowing different mean prices,

    σₓ + σᵧ ≥ √(p/(1−p)) |μₓ−μᵧ| ≥ .139 |μₓ−μᵧ|.

The means and widths refer to J on separate ensembles. A flag can disturb
J. This excludes a strictly disjoint sharp price assignment to these
preparations, leaving open escape to larger distances and binding for
a different preparation or a body with appreciable tails.

## A bound including all later returns

The following proof applies to **all** orders, charges and colour phases
of this same inventory. Let T be any number of successive sweep boundaries
and H the sum of their free gap probabilities, each measured on fresh copies.

| Reader | Free bound | Mean first detection with monitoring, in sweeps |
|---|---|---:|
| Electric gap | T ≤ 7,771 H + 14,582 | ≤ 14,582 |
| Vacancy gap | T ≤ 27,991 H + 46,630 | ≤ 46,630 |

For the monitored experiment ask just the binary question at release and
after each full sweep. Keep the negative alternatives coherent and stop at
the first yes. The mean counts delays from release, including zero. For
example the chance to miss the electric gap through 29,164 sweeps is at
most half. Restarting the bound on any surviving preparation gives at most
2⁻ᵏ after k such intervals. The two experiments have different dynamics.

### One ordered marker

Call the M zeros or vacancies markers and the other 2n reports units.
For the two rows (M,n) is (4,4) or (2,5). Use only the position of the
r-th marker in each possible report. This ordering neither marks a physical
member nor records an intermediate event. For monitored flights use
unnormalized probabilities of the surviving copies just after each question.
For free flights keep every copy.

Sum over the T sweeps. Let q(r,c) count in expectation how often marker r
has c units on its left at the start of a sweep. Its site is r+c−1, numbered
from zero. At any other fixed stage in each sweep the sum for that same
site differs by at most **one**. Indeed only the two adjacent contacts
can move this order statistic. Each acts once. If just one has acted,
the difference is the summed change in the chance to lie on one side of
that link. No other visit changes that chance. If both have acted, use
the change in the site probability itself. Either sum telescopes to
final minus initial probability plus the discarded hits on that event.
Final surviving probability plus all discarded probability is at most one.
A diagonal gap question preserves every such probability when both outcomes
are included.

Let u(r,c) count a marker r at this site immediately followed by a unit,
just before this link acts. Let v(r,c) count the reverse pair at the same
visit, with v′ its count just after. Use 1 ≤ r ≤ M, 0 ≤ c < 2n. Then

    u ≤ 6v + 4,                 u(r,c) ≤ 6(q(r,c+1) + 1).

In the [registered exchange](../../SPEC.md#the-local-comparison) the hop
probability exceeds .49 on every such pair. The cut changes by at most
three within [−6,6], so the squared cost changes by at most 27. The
[rational sinc bound](first_gap.md#why-every-compact-input-can-open-the-middle)
applies. Take norms across all a priori alternatives and all sweeps.
The triangle inequality gives

    √(.49 u) ≤ √v′ + √(.51 v),
    .49 u ≤ 1.7 v′ + (17/7) .51 v.

This allows maximal destructive interference. Use v′ ≤ v+1 by the same
single-link balance, or bound both v and v′ by q(r,c+1)+1. The two
coefficients after division sum to less than six.

### Consecutive markers

At the visit for (r,c), a marker not followed by a unit must be followed
by marker r+1. The very same pair is counted by taking marker r+1 with c
units before it and excluding a preceding unit. Thus, using site counts
at this visit, the exact identity is

    q_visit(r,c) − u(r,c) = q_visit(r+1,c) − v(r+1,c−1).

The right side vanishes for the last marker, and v(s,−1)=0. In particular
the two counts on the right use the very same link. Define

    Z(r,c) = q(r,c) + Σ_{s>r} v(s,c−1).

Sum the identity from r to M. Replacing visit counts by start counts costs
at most 1+2(M−r). Use the second hop inequality for r and the first for
all larger indices. This gives

    Z(r,c) ≤ Σ_{s≥r} u(s,c) + 1 + 2(M−r)
           ≤ 6 Z(r,c+1) + 7 + 6(M−r).

At the middle, Z(r,n) ≤ (M−r+1) H + (M−r), since every marker there
implies the gap at that stage. For monitored survivors set H=0 at every
start. Iterate to the left and reflect the proof for the right, replacing
M−r by r−1. Add the middle q(r,n) ≤ H once. With L = 6+6²+…+6ⁿ this gives

    Σ_c q(r,c) ≤ [1+(M+1)L] H + (M−1)L + [14+6(M−1)] (L−n)/5.

On free copies the sum is T. On monitored copies it is the sum of survival
probabilities through T start questions. Taking the increasing limit gives
the expected first detection time. No infinite propagation is required.

## A common price floor

For any preparation stationary at sweep boundaries apply the proof per
sweep. The marker marginals q(r,c) are identical at every stage since
each link has zero net order flow. There are no endpoint errors. In the
electric comparison let h(c) = Σᵣ u(r,c) for c < 8. Summing the consecutive
marker identity from the first marker gives h(c) = Σᵣ v(r,c−1) for c > 0,
because q(1,c) = v(1,c−1). Use the latter sum to define h(8). Thus

    maxᵣ q(r,c) ≤ h(c) ≤ Σᵣ q(r,c),   h(c) ≤ 6 h(c+1),   h(c+1) ≤ 6 h(c).

The first lower bound follows by summing from any r, or reflecting at
the last position. The reverse hop bound exchanges the pair directions.
Write m(c) = Σᵣ q(r,c) for the mean number of markers at each rank and put

    A = m(0)+m(8),    C = m(4),    D = m(1)+m(3)+m(5)+m(7),    E = m(2)+m(6).

Since h(c) ≥ m(c)/4, the four odd ranks give D ≥ (A+2C)/24 by stepping
once from ranks 0,4,4,8 respectively. Two steps from each endpoint give
E ≥ A/144. Each marker at rank c adds at least the squared distance of
c from a multiple of four to the charged base cost of 12. Consequently

    mean Q − 12 ≥ D+4E,
    141 D + 594 E ≥ 10(A+C),
    151(D+4E) ≥ 10(A+C+D+E) = 40.

So the mean Q at each visit is at least **1852/151**. Exchange adds a
nonnegative price.
By the [conserved duration construction](../consensus/lapse.md), the mean
generator per visit projected onto equal sweep-phase blocks is therefore
at least **463/4077** on the entire inventory. Every ray in each such block
is stationary. This covers the minimum-price separated preparations too.

**Control and scope.** Withhold contacts 1 and 9 while the eight charged
reports occupy 2…9. Their interval can stay exactly packed, invalidating
the first-hit conclusion on this changed schedule. Under the registered
schedule neither a stationary preparation nor a recurring free motion can
avoid either broad gap forever. A gap need not persist. The theorem allows
immediate return, charged groups, and different colour partners. It gives
no all-time guarantee for two neutral determinants, no relative binding
energy and no verdict on a bound internal mode with spatial tails.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.rank_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rank_gap"
~~~

Use `--mounted` on the first command for the mounted priorities.
