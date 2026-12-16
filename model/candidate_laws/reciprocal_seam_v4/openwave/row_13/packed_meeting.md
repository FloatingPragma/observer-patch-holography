# When do the two colour triples actually meet?

**One sweep suffices on both specified determinant launches.** On placement B₁ the first
visit already makes six colours inseparable across every division. At
four the same holds on a readable fraction of **at least 37.47%** of
all admitted trials on either guide. At later times a weaker test rules
out indefinitely changing the division to keep two independent teams
on a pure guide.

[Receipt](packed_meeting.json) · [Calculation](packed_meeting.py) ·
[Full amplitude replay](test_packed_meeting.py)

## 2a · Two readings on the same releases

Use the [packed colour launches](packed_turn.md), Level 202 radius 7,904,
release `20261203-electric-seams-v1`, inherited manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The twelve holders from 1557806156 to 1557806862 in receipt order count
ABCD from before A on matched local records including waits. Keep all
electric writes, faces parked, exterior zero and companion 1557806159
upper on N or lower on P. Entering flux is 0 or −3 respectively. Start
CCUCCDCCD on N or CCDCCUCCU on P at slot j=0…3, vacancies elsewhere.
On the six positive C ranks supply the normalized colour determinants
d = det(123) det(456). Allow arbitrary mixtures and coherent sums over j
within one inventory. These are simulated follow-ups using supplied
launches and terminal comparisons. Record preparation rejects separately.
Stop each fresh copy once, with no earlier interrogation.

At four report occupation and positive locations. Decode whether positive
ranks 3 and 4 received a common turn. The probability p is the average
of this table with the launch placement weights, independent of phase.

| p | B₀ | B₁ | B₂ | B₃ |
|---|---:|---:|---:|---:|
| N | .50095373 | 1 | .37477333 | .74940697 |
| P | .50009320 | 1 | .37573024 | .75002983 |

**Decoder.** Link 4 serves in A with both ends occupied, then never
again in this sweep. Occupation through slot 4 inclusive therefore gives
5−j. Each link serves just once. The change of positive count to its left
fixes whether a positive crossed and in which direction. Play those
changes in service order to identify every positive pair served. In
particular the middle pair starts at 3+j and 4+j. If it pulls apart
before that service it cannot meet elsewhere without reusing a link.
It can meet at most once. B₂ must wait for D. This reconstruction
identifies the turns common to all amplitudes for a report, without
assigning intermediate measured trajectories. The same prefix argument
applied separately to each stock gives unique stock paths. The receipt
computes their weights with the [electric transfer](verify_packed_phase.py)
in 144-bit balls, absolute error below 10⁻¹⁴ after dividing by 10¹⁴.

**Separate price check.** Stop fresh copies just before each visit t.
Record oₜ for serving positive ranks 3 and 4 together **and** receiving
the [odd exchange sign](../../SPEC.md#switching-contacts) there. Count
every other trial as zero. Until that service the other positive turns
only multiply d by phases. Each of the two colours comes from a separate
determinant, giving swap mean 1/3. Consequently

    3 Σₜ oₜ = p,       (π/2) Σₜ oₜ = πp/6.

This prices only that exchange contribution to the four active generators.
Absolute error ε per rate costs at most 13ε in the first equality. The
replay checks the entire four-column odd effect including off-diagonals.

## 1 · What those meetings do

For each meeting report compute x from d by applying (I+iS)/(1+i) on
each decoded positive pair in order, S its colour swap. Stock amplitudes
and electric phases factor out, so this specifies the normalized colour
ray even when the weak positions remain unresolved. For every one of the
27 decoded meeting lists the largest squared overlap with a product
across **any** nonempty division is exactly 5/9.

Indeed, as in [the nine-register test](packed_nine.md), a Schmidt weight
above 1/2 in a singlet forces an invariant ray on the smaller side.
Only a triple can supply one, its determinant, forcing the complementary
determinant too. Integer arithmetic on the 90 balanced words checks all
ten determinant products. The original d attains 5/9 from its single
middle turn with swap mean 1/3. The independent replay checks every cut.

Score the projector onto x on meeting reports and zero otherwise. Use
the [independent four bases](packed_nine.md#2a--estimating-f-from-local-answers)
on the six positives, taking the expectation in x of the product of
the reported matrices 4P−I. This supplied estimator can cost many copies
(absolute score at most 3⁶). Its mean F=p on the release. Omitting just
the middle colour turn while retaining motion and electric phases gives
the identical meeting rate but F=5p/9. Even allowing rearrangements and
nonsinglet rivals, (9F−5p)/4 lower bounds the weight of genuinely
six-colour components on meetings per admitted trial. Absolute error ε
in each of F and p costs at most 3.5ε in that bound.

## 1 · Can a different division work at each later stop?

For **any singlet input** in either inventory, every window of 56 visits
contains one of its 57 stops where **all ten** triples containing rank 1
have common-basis repetition probability above 1.42 per million. Use
fresh copies for the stops, with no selection on positions. All ten
frequencies use the same six reported letters.

For a determinant product D let q(D) be its weight ignoring layout.
The [repetition identity](packed_turn.md#1--a-recurring-less-selective-test)
gives 3(1−q(D))/4 on its triple containing rank 1. Choose a maximizing
D at each stop and put f=1−max q(D). One visit preserves the pattern
of positive pairs served because every active link preserves its positive
count. Within each pattern the ordered colours undergo disjoint turns.
The calculation checks by integers that the squared overlap of an
incoming D after these turns with an outgoing D′ is at most 5/9 if
D changes or a served pair straddles D. The norm of the sum of two
ray projectors is one plus the absolute overlap. Summing over patterns,

    f_before + f_after ≥ (1−√5/3)c,

with c=1 for a change of maximizing division, otherwise the probability
of at least one straddling service. If the division stays fixed, pick
one adjacent rank pair straddling it. Its left rank has seven possible
sites. Each link serves once per four visits and transfer squared is
at least .49 (cut-square change at most 32). The
[contact inequality](rank_meeting.md#1--no-perfectly-separated-sector-on-the-finite-guide)
from the midpoint out to 4×7 visits either way gives some c at least
1/67183. At one of the two stops the minimum repeat rate is therefore
at least (3−√5)/(8·67183).

**Extra purity premise.** Let Π be the complete guide purity, measurable
by the mean [whole-copy exchange sign](history_sign.md#what-the-observers-do)
including writes on independently matched copies. In singlet support
any product splitting the six ranks between two teams, even allocating
colourless registers to the teams, must have colours D for some division
by the invariant-ray argument. Hence in any such mixture Π is at most
max q(D), by averaging its own component expectations. A minimum repeat
rate above 3(1−Π)/4 excludes this mixture. Errors ε on each rate and
on Π cost 1.75ε. The pure packed launches keep Π=1 under free evolution.
A mixture of the ten determinants illustrates why repeats alone cannot
exclude variable teams. This later conclusion concerns the **whole**
guide and allows loss of entanglement in the reduced colours.

The bounds depend on this finite width. They give neither uniform
localization as walls recede nor total switching work, breakup energy,
charge profile or a rest comparison. The [OW-04 test](../row_04/SCOPE.md)
has a different inventory.

Run from the repository root with one BLAS thread

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.packed_meeting"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packed_meeting"
~~~
