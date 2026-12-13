# Can observers predict the third sign after the partners change?

**Two even signs force the third even.** Five choices of partners suffice to get all three signals together at least 15% of the time, at any chosen count, even with a moving vacancy. There is also a more selective comparison. Two independently prepared colour determinants give exactly 20%. The four low lines give over 22% on the ten holders and over 21.3% through forty counts with the eleventh holder.

[Terminal frequencies](collective.json) · [Calculation](collective.py) · [Integer identities and controls](test_collective.py)

## The five choices

Use the [same launches and clocks](spare_rank.md), ten holders from 1557806147 to 1557806862, then the trial with 1557806145 initially vacant. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. Prepare [any input in the four lines](low_four.md) before A. Keep zero exterior, parked faces and every electric write and wait. The eleven-holder flight adds the spare at release. These are simulated follow-ups.

At the chosen stop locate the six positives without copying their colour names. Number them 1–6 along the path. Draw one row uniformly, independently of the release. Ask for the three exchange signs on its disjoint pairs. Every pair occurs exactly once in the list.

    12 34 56
    13 25 46
    14 26 35
    15 24 36
    16 23 45

The terminal comparisons need the same colour chart and supplied joint detectors, including remote pairs. They can be staged by [booked permutations](../../../reciprocal_seam/openwave/row_13/PAIRING.md) with writes reversed after staging. No route or partner is recorded in flight. The choice of five was exploratory.

## Which alternatives can this exclude?

Divide the six positive ranks into any two triples, each in its own alternating colour determinant. Three of the rows pair two members of the same triple, forcing an odd sign. The two other rows compare across the division and each has probability 1/2 of three even signs. Thus any classical mixture of these assignments gives 1/5, even if the partition depends on the positions or on the spare filling.

The frequency advantage persists over all inputs to these two experiments.

* **Above .220** on ten holders at any count. Four offset comparisons suffice because whole sweeps preserve the space of preparations.
* **Above .213** with a mobile vacancy at every count 0 through 40. For counts 1 through 40, writing F for an occupied spare and E for three even signs, **Pr(E and F) − .2 Pr(F) > .011**. All misses remain in the denominator. The [fixed pairing guarantee](spare_rank.md) already fails at count six.

This excludes the mixture at the time of reading. Coherent sums of determinant assignments, or an earlier split followed by renewed interaction, can produce a signal. The eleven-holder test gives no permanent advantage over .2. It transfers neither the ten-holder price bound nor a species label.

The receipt gives probabilities in billionths on the four lines individually and each pairwise sum with relative phase 1 then i, normalized. The checks recover the smallest eigenvalue of each effect using the [same inversion](steady_pair.md#why-the-bounds-have-no-last-sweep). Allow .00002 in operator norm per effect including the [column error](steady_floor.md), assuming propagation and reconstruction within .00001. These are conditional numerical tolerances.

## One fixed question on the ten holders

For a simpler rejection test, ask whether ranks 123 and 456 are both in
their respective alternating determinants. This is a joint projection on
the six colours, with all layouts counted. Every different division into
two triples is one exchange across the chosen division, up to exchanging
the two sides and reordering inside them. Each determinant has single-rank
colour probabilities I/3. Exchanging one rank between the two determinants
therefore gives overlap of magnitude tr[(I/3)²] = 1/3. The
[integer check](test_collective.py) verifies diagonal overlaps 36 and
off-diagonal magnitudes 12 before normalizing the ten columns.

Thus any classical choice of determinant assignment, even one made
separately on each layout, gives probability (1+8w)/9, where w is the
total probability of choosing 123 and 456. A coherent layout superposition
with one assignment per layout obeys the same formula because the
measurement keeps layouts orthogonal. The [four low lines on the ten
holders](low_four.md#which-signals-persist) give **less than .0262**
at every chosen count for this one question, below the floor 1/9.
Even an incoherent fraction of such assignments within a more general
preparation must be below 9 × .0262 = .2358 at that stop. This argument
allows neither interference of different assignments on the same layout
nor inference about a prior stop followed by renewed interactions.

## Exact results without a last count

On the 90 words with each colour twice, let B contain all ten products of two alternating triples with entries 0, ±1. The [test](test_collective.py) checks H = BBᵀ, HB = 72B and tr H = 360. Thus H/72 projects onto the five-dimensional colour singlet space. Every swap commutes with H. A vacancy or weak exchange preserves positive order. Electric phases depend only on charges. Every signed input therefore stays inside this space even conditioned on a terminal charge layout, on either guide.

For a matching, take the product of I ± swap on the three pairs. It is eight times the joint sign projector. Each product with exactly two plus signs annihilates B, proving the third-sign prediction. Each all-plus projector has rank one on the singlets. Hence four or fewer fixed matchings have a common blind direction there. For Q the sum of the five all-plus products, the integer check gives

    (Q − 6I)(Q − 16I)B = 0,      tr(QH)/72 = 40.

The detector Q/40 has eigenvalues .15 four times and .40 once. This proves the all-time floor and minimal count of fixed settings for a uniform positive guarantee on this entire space.

**Control with identical stock counts.** Draw uniformly from all fifteen matchings instead. The probabilities in order of zero, one, two or three even signs are (1,3,0,1)/5. Copy all six names at release and leave the copy unread. The probabilities become (2,9,12,7)/30. The integer test sums all sign products and checks both the action on B and every word's diagonal. These sums commute with all permutations, so both predictions hold at every count without selecting positions. Even two independent determinants pass the first histogram.

The event “at least two odd” has probability .8 on the singlets. On their orthogonal complement its effect multiplied by 120 satisfies a polynomial with roots 0, 24, 36, 40, 60. Thus a measured rate p gives a lower bound on singlet weight of (p − .5)/.3, complementing the [one-pair test](../../research/repair_geometry/SIGNALS.md). This tests collective coherence beyond mere inventory. It cannot identify the original partners.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_collective"
~~~
