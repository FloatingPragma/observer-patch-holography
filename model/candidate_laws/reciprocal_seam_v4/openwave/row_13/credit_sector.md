# How much credit must be available for the first two gaps?

**On N the sharp ceiling for a possible opening is 16.404264690877 rungs.**
Below it, at every age the two dividing gaps together contain at most one
vacancy. At the ceiling the two gaps can coexist at count nine with the
three charge and colour tags. P can do this without exceeding its launch
price of 30. This threshold applies to a specified series of binary price
checks. A separate inequality applies to releases with no intermediate check.

[Calculation](credit_sector.py) · [Receipt](credit_sector.json) · [Checks](test_credit_sector.py)

## 2a · What the observers compare

Keep the [idle launch test](idle_gap.md) and its parked companion 1557807087.
This is a simulated follow-up on Level 202, radius 7,904,
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Use either low line on places 446…455. At G require the ordered triple
charges in thirds (−1,2,−1) N or (2,2,−1) P, two positives per triple,
the three even positive pairs and one specified initial price. Count every
miss. Start at A and include waits in the continuing records.

At each switch check whether the **total active price** lies within the
ceiling. Preserve coherence within the yes answer. Stop on failure.
Count one rung per 1/108 radian per record. Retain the same fixed exterior,
electric terms and subtraction of 444 × 9 on P. At B9 use the joint
terminal test for both gaps and the original tags. In particular 1557804672
and 1557806848 must report vacancies at 448 and 452. The [receipt](credit_sector.json)
gives the local holders in order. At other ages count vacancies between
occupied ranks 3 and 4 and between 6 and 7 wherever they occur.

| Start | Required extra credit | Joint probability on line one | Line two |
|---|---:|---:|---:|
| N at 12 | 4.404265 | 4.11 × 10⁻¹² | 3.06 × 10⁻¹¹ |
| N at 16 | .404265 | 4.45 × 10⁻¹³ | 1.09 × 10⁻¹² |
| P at 30 | 0 | 2.18 × 10⁻¹¹ | 1.25 × 10⁻¹¹ |

## 1 · Why the N exclusion has no age cutoff

Let R be the electric price, Sᵢ a disjoint active swap and dᵢ the price
before minus after that swap. Write g = 27π. By the
[commuting link calculation](peak_credit.md), the lower spectral edge
before colour restrictions on each orbit of stay and swap choices is

    L = R − Σ dᵢ/2 − Σ (√(g² + dᵢ²/4) − g).
    L* = 16.5 + 2g − √(g² + 1/4) − √(g² + 16).

Each swap changes only its own cut. The midpoint R − Σ dᵢ/2 and the
absolute differences are constant throughout an orbit. Starting with
all 24 admissible N words, keep an orbit when its midpoint is at most
16. A midpoint of 16.5 with nonzero absolute differences 1 and 8 gives
exactly L*. For every other rejected orbit the integer bound
672 L ≥ 672 R − Σ (336 dᵢ + dᵢ²) exceeds 672 × 16.41. Thus excluding
prices at and above L* permits only the kept orbits. The inequalities
16.40 < L* < 16.41 follow by rationalizing the two differences of roots
and using 84 < g < 85.

Include **every** word on each kept orbit. Propagate those sets in order
through A…G. The idle set after sweep two is identical to the one after
sweep three, with 94 words. Across the 284 distinct words, none reaches
left of 443 and the only gap pairs are (0,0), (0,1), (1,0). The left
truncation at 438 therefore removes no contributing contact. This finite
closure includes arbitrary internal colours, charge rearrangements during
motion and correlations with a spectator. It allows repeated visits of
the same matching and inserted diagonal waits, since a retained orbit
is closed under that matching. It requires the registered order of the
different matchings and excludes a controller moving stock on a switch.

## 2a · An implication without intermediate checks

On fresh launches record **only one** active price comparison at a chosen
visit, or only the terminal occupancy on another copy. Let pⱼ be the
joint rate of initial acceptance and price at least L* at j. Then for
every finite stop n on N,

    Pr(initial acceptance and total dividing width ≥ 2 at n) ≤ Σⱼ₌₁ⁿ pⱼ.

To see this, purify the accepted launch as x, with norm squared its
acceptance probability. Pull each strict low projector Pⱼ and the final
opening projector Π back to release by the uninterrupted evolution.
Set x₀=x and xⱼ=Pⱼ xⱼ₋₁. Support closure gives Πxₙ=0. The two terms in

    x − xⱼ = (I−Pⱼ)x + Pⱼ(x−xⱼ₋₁)

are orthogonal. Squaring and summing gives
‖Πx‖² ≤ ‖x−xₙ‖² ≤ Σ pⱼ, with no extra factor. A uniformly chosen price
stop estimates the right side divided by n. An absolute rate error ε
there costs nε in the bound. The sum may exceed one. This does not
identify which visit carried a high price on an unmeasured trajectory.

## Why the ceiling can be reached

Use the closed interval through L* on N and through 30 on P. On the
nine-visit cone the next eigenvalue in one orbit is at least 2g above L,
so only the lowest branch contributes. For unequal stocks its link
projector sends the input to itself and its swap with coefficients
(1−dᵢ/(2hᵢ))/2 and g/(2hᵢ), with hᵢ=√(g²+dᵢ²/4). For equal positives
project onto even exchange. Multiply by exp(−i L/108) per visit. The
[tests](test_credit_sector.py) independently diagonalize the full
matching blocks in the five-dimensional colour singlet representation.
At B9 each terminal word belongs to a single orbit with only one accepted
price. Reading the tags within each word therefore gives the same rates
if a bank retains that last price. The terminal test ends the trial.

For a sharp initial price, the [conserving switch](spread_bank.md#how-the-instrument-pays)
translates each comparison into a binary test of the bank's remaining
credit. One may even forbid an overdraft on rejected trials. At fixed
total equal to the ceiling let P,Q select affordable prices in the old
and next matching. On the old affordable space use success amplitude
QP into the next space and failure amplitude √(P−PQP) into the old
space with a stop flag. The squared norms sum to the input norm squared.
Embed each space by pairing price e with the bank level total minus e.
This is an isometry at fixed total, extendible with supplied flags, levels
and compensated phases. Successful branches implement exactly the stated
checks. This construction prices the switches through B9. It excludes
the launch, flag reset and terminal instrument costs.

Use the [line uncertainty](free_pair_gap.md#numerical-scope) of 10⁻⁵ in
norm within the singlet support. The terminal transfer Frobenius norms
are below .00008, including 10⁻¹⁰ numerical allowance. Subtract 10⁻¹⁵
from each computed rate and .00008 × 10⁻⁵ from the resulting amplitude
before squaring. Each listed rate exceeds 4 × 10⁻¹³. No sampling precision
at this level is assumed. The test requires resolving the stated spectral
classes. A finite bin through 16.41 gives the same N witness. The
attainment rates apply separately to the two lines and their mixtures.
A coherent combination can suppress the B9 signal. The strict exclusion
holds for every combination.

The calibrated active spectrum supplies a barrier to this opening, even
when the endpoint [net work](idle_gap.md) vanishes. A binary check can
change the subsequent motion. Neither the barrier nor the price tails
prove persistence of an unassisted charged body, permanent escape,
or a supplier-independent rest energy. The [OW-04 result](../row_04/SCOPE.md)
uses an equal-charge signal. The comparison here tests a separation
condition for OW-13 and supplies no mass ordering or absolute masses for
OW-14 or OW-15.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.credit_sector"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_credit_sector"
~~~
