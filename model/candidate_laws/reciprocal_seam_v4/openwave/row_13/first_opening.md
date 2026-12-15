# How much does the first free opening cost?

**An initially touching pair can open in one unforced visit while keeping
both alternating colour signals.** On N the opening probability can reach
46.87% with a net return to the preparation store on every incoming line.
Requiring 51% would instead cost the store on every line. This sharp
relation applies to a single visit. On continuing into the second, the
example loses some tags and costs considerably more on N.

[Predictions](first_opening.json) · [Calculation](first_opening.py) ·
[Independent colour and price checks](test_first_opening.py) ·
[Two-visit control retaining the tags](two_openings.md) ·
[Earlier separated launches](mobile_threshold.md) ·
[Unchanged incoming lines](release_gap.md)

## 2a · Compare actual releases on the same guide

Use the [Level 202 path](neutral_reach.md), radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups. Keep 1557807087 parked with the upper
on N or lower on P. Number the mobile holders from 1557807085 to
1557806862 as 0…455. Keep faces parked, the exterior fixed and all
reciprocal writes active. Release before A. Each holder counts continuing
records including waits. Stop on separate copies before A, after A or
after B. Never condition a flight on an earlier result.

Compare the ordered charged addresses. At release require the cut
after charge four on N or three on P to read zero, with the next charge
adjacent. Test the [alternating colour comparison](singlet_cuts.md) on
the first and last three positives. Count a later opening when both
triples pass, the specified cut still reads zero and there is at least
one neutral place between those charges. An upper is allowed. In the
examples every such place is vacant. Record the tags separately too.

The [two low lines](free_pair_gap.md) as supplied originally **fail**
this launch test. Use them here as inputs to a paid preparation.
Its entire output already has two screened groups, touching with
probability one. No pulse creates a gap. The visits that follow are
ordinary free turns. These are rank signals. No history of individual
colour names is inferred.

## 1 · A sharp first-visit bound with neither endpoint restricted

Let H be the mean active price at release in radians per continuing
record, removing only the parked link. Read it from the electric squares
and the odd rates on separate copies. Write a for the number of exposed
flanks. The left charge at the touching cut is exposed if the active
matching joins it to a neutral place immediately to its left. Use the
reverse rule on the right. Let m be the mean of a. Set

    g = π/4,   w(q)² = g² + (q²/216)²,   p(q) = (g sin(w(q))/w(q))²,
    p = p(1) = .49999627166…,    b = 12/108 on N or 11/108 on P.

Every initially screened touching input satisfies

    H ≥ b + (g + 1/108) m,
    Pr(open) ≤ min{p m, p + p(1−p)(m−1)},    0 ≤ m ≤ 2.

The upper bound even allows ignoring the colour requirement. Both
inequalities are simultaneously attainable at every m on N.

* In each active two-site block or idle singleton fix the numbers of
  positives, lowers and neutral places. These are conserved by the
  visit. Thus different block totals do not interfere in either the
  price or the gap reading. The two central charges either share a
  block or occupy consecutive blocks. To touch initially in different
  blocks they must be at the facing ends. Only an exposed charge can
  move out to open a gap. Its swapped layout is absent on input, so
  the exchange price is exactly g for each such flank. All other
  exchange terms are nonnegative.
* The minimum internal squared-cut sum of a screened quartet is six
  (lower second or third). On P the left triple starts with incoming
  field −3 and has internal sum at least five. The preceding extension
  adds nonnegative price. An exposed flank adds at least one to the
  squared sum by stretching an internal spacing with nonzero field.
* The [local exchange](../../SPEC.md#the-local-comparison) on an exposed
  charge q facing a neutral changes the incident square from q² to
  zero. Its transfer probability is p(q), even if the neutral labels
  correlate with other sites. The two transfers factor within each
  fixed block inventory because the incoming cut of each block depends
  only on earlier totals. Each exposed block has a unique initial
  charge position. Since p(−3) < p, the opening ceilings at a=0,1,2
  are 0, p and 1−(1−p)². Their concave interpolation gives the bound
  for arbitrary coherent superpositions or mixtures. No observation
  is inserted in the flight.

For 51% opening on N the price must exceed .93756. If initial touching
and screening fail with probability e, compare to the normalized
projection on success. The trace distance is at most √e by purification.
Subtract √e from the target probability and call the resulting price
floor L. For a purified input x and the initial success projector Π,
the [whole-guide price bound](charged_reach.md) gives

    √H = ‖√Ĥ x‖ ≥ ‖√Ĥ Πx‖ − ‖√Ĥ (I−Π)x‖ ≥ √((1−e)L) − √(167 e).

Here Ĥ is the positive active price operator. Square only a positive
lower bound. Even at √e = .000060 this gives H > .93587 for a 51%
true opening. This uses no assumption about the phases of failed
attempts. For an exactly touching target the supplied .000035 launch
vector error alone gives e ≤ 1.225×10⁻⁹. A different preparation
requires its own initial failure bound.

## 2a · Preparations attaining the bound

Each row below gives two possible left endpoints k of the touching
cut k|k+1. The [receipt](first_opening.json) gives the corresponding
observer pairs. C is a positive, L a lower and a dot a vacancy.
Keep the two alternating triples throughout the specification.

| Exposed | k for lines 1, 2 | Left | Right |
|---:|---|---|---|
| 0 on N | 60, 69 | even sum of CLCC and CCLC | same |
| 1 on N | 29, 161 | CLC.C | CLCC |
| 2 on N | 52, 320 | CLC.C | C.LCC |
| 2 on P | 52, 320 | CC.C | C.LCC |

End the left word at k and start the right at k+1. Normalize each
even sum. Put one upper in the equal sum on 254,255 on N. On P
put two in the equal sum of all placements on 254…256. Fill the
remaining places with vacancies. Upper contacts are even on A.
With zero exposed, A swaps only the interior alternatives in each
quartet. Otherwise A acts on exactly the indicated flanks among
charged sites. Every exposed charge is positive, and A brings no
two teams into colour exchange. All ideal trials pass both signs
and both outer guards before and after A.

For any chosen m on N combine the rows at the adjacent integers with
squared amplitudes interpolating m, separately on each line. Use
m=15/16 in the receipt. The passive term is coherent with the exposed
term. Its misses are included. On P use the last row. The two
[neutral removal tests](free_sector.md) give squared norms two on N
and four and twelve on P, exactly as on the incoming lines. Each sector
projection preserves charge locations. The input and target columns
remain mutually orthogonal across the two banks and within each bank
on every occupied sector. Thus the same sector-by-sector two-column
reflection works for any input amplitudes, without reading the line.
The distinct centres have disjoint charge supports even after the
first two visits. All reported means interpolate between the columns.

## 2a · The next appointment checks how long the result lasts

| Inventory | Gap with both tags after A | After B | Both tags after B | H on A | H on B |
|---|---:|---:|---:|---:|---:|
| N | .468747 | .234375 | .791665 | .856102 | 3.25704…3.99336 |
| P | .749996 | .499998 | .888887 | 5.77450…28.10784 | 8.51413…30.84747 |

On P two vacancies open together on .249996 of all attempts. On
every exposed row B serves the original touching link. If both
charges stayed, the [middle colour turn](fragment.md) loses the
alternating signal on 4/9 of that weight. If one moved, the other
can close the gap with probability p. If both moved the intervening
places stay empty. The two neighbours farther out are charged, so no
additional vacancy enters there. In the passive row B cannot open
the cut or exchange ranks three and four. Holding only the exposed
A exchanges while retaining electric waits gives zero openings.
Holding only the original touching link at B preserves both tags.
These altered visits are controls.

The test evolves all 90 colour assignments by local exponentials and
recomputes the active mean including coherences. The receipt uses
simpler B prices because no B exchange of unequal stock labels joins
two occupied layouts. A positive pair costs 2g in one team or 2g/3
across teams. The receipt rounds to units of 10⁻¹⁰. At .001 absolute
frequency error plus .000060 in apparatus trace distance the first
gap exceeds .467 on N and .748 on P. Both later declines resolve.

Use the [conserving pulse and switch stores](paid_breakup.md) with
the [same allowance](mobile_threshold.md) of .006 per controlled
price including .00012 instrumental error. The cumulative mean loss
through A is H on A minus the incoming A reading h, since that visit
preserves its price. Through B it is H on B minus h, including the
actual switch. On N, .873 < h < .928. Every input returns over .010
through A but needs over 2.32 through B. Even allowing .006 price
error and √e ≤ .000060, 51% true first opening requires a positive
debit on N. On P, h ≥ 446×9/108, so over 6.3 returns through either
visit. Much of this is the long initial electric segment to the parked
lower. It cannot be attributed to the internal binding of the groups.

The threshold is for endpoints of these operations and cumulative
means, excluding apparatus construction, transient capacity and reset.
The exact launch condition requires a supplied preparation. Neither
a long-lived separation, a conserved binding energy nor a physical
rest mass follows. The [uniform terminal survey](separated_limit.md)
prices a different question.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.first_opening"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_first_opening"
~~~
