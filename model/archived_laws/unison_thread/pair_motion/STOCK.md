# When does counting completions measure an area?

**The entropy and openness derivatives cancel exactly for these
reports. Using only the measured early transfers to price the area
fails.** The strongest test keeps their whole distribution unchanged.
The result concerns one proposed inside report and controlled
mixtures. It leaves the physical area and the choice of a bulk
entropy open.

[Preparations](README.md) · [First plan](STOCK_PLAN.md) ·
[Clock counts](stock.json) · [Ballot plan](BALLOT_PLAN.md) ·
[Combined counts](ballot.json) · [Audit](ballot_audit.json) ·
[Finite proofs](Balance.lean)

## 1 · 2a · 2b · The finite stock

The inside reading is the label at which home 0 receives its seal.
Its counterpart at 79 and those at 47 and 11 give exactly the same
partition. In these runs each seal is twelve labels past the last
active write. The reference active interval is $\pi/(6\log3)$.
The terminal statistic includes delivery. Its changes record a
waiting duration, with no implied redshift.

For each fixed probe orientation and start, read the two cap
signs and six release comparisons on delivered edges. Count
each of the 256 distinct exterior reports once. The histories
are fully settled, including all later transport. The apparatus
fixes other draws and the unordered offer values at fixed
cap setting. On this restricted experiment each exterior report
determines one inside answer. This statement of completeness
does not extend to arbitrary Thread histories.

Weight the assignments by $(1+zs)/256$ for $-1\le z\le1$, with
$s=1$ for opposite signs and $s=-1$ for equal signs. These
are experimental preparation probabilities. All release choices
remain uniform within each setting. At a label t let $d_t$
be its number of completions and $r_t$ the signed excess.
Then $p_t(z)=(d_t+zr_t)/256$. In nats, for $Z=256$,

$$
 S=-\sum_t p_t\log p_t,\qquad K=\sum_t p_t\log d_t,
 \qquad S+K=\log Z-D(p\Vert d/Z).
$$

By [the spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
Proposition `prop:finite-record-bound` and equation `eq:stock`,
this reaches its ceiling at zero by the preparation weights. Hence

$$
 S'(0)=-K'(0)=-Z^{-1}\log\prod_t d_t^{r_t}.
$$

[The reader](stock.py) calculates each product as an exact rational.
This derivative is per unit of mixture parameter, half the endpoint
contrast for a linear mean. It compares distributions across
histories. There is no assumption that a lone record supplies
the preparation frequencies.

| Start | q at 47 | Seal values | Mean label slope | Clock entropy slope | Joint entry bit entropy slope |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1591014 | +1 | 26 | 0.28125 | 0.154414 | 0.047328 |
| 1591014 | −1 | 28 | 1.82422 | −0.052289 | 0.012938 |
| 1591006 | −1 | 30 | 0.36328 | 0.080880 | 0.047328 |
| 1591006 | +1 | 16 | −0.33594 | 0.008460 | 0 |

Taking the entire pair of first destinations as the inside report
instead gives **zero** entropy slope in every panel. At zero their
reference distribution factors. With both marginals fixed, the log
of that product has constant expectation. Reducing the pair to
a joint entry bit loses this property. The physical choice of
inside matters.

## Why a quadratic price fails

Write the measured first transfer as $f=d_q+\sigma p+\tau k$ with
the two cap signs $\sigma,\tau$. For any common affine plus quadratic
survey of f the derivative of its mean is
$-(p^\top M k+k^\top M p)$, where M is its quadratic matrix.
The probe transfer $d_q$ cancels. The formula holds even for
anisotropic coefficients. The measured angular cost gives 0.02642443
in both orientations. Yet the clock entropy slope on 1591014
changes sign. One common area derivative cannot balance both
clock slopes at any common price. [Lean](Balance.lean) checks
the quadratic identity and the reversal given the two measured
ratios. [Tests](test_motion.py) compare the ratios with the counts.

## A stronger comparison within one stock

On 1591014 with $q=1$ change just the initial ballot within the same
class order, using the ballot from 1591006. These are two different
initial preparations. The legal service replays within each one
agree. The [independent replay](ballot_audit.py) found the same
later offer winners through each shorter history. Across all 256
pairs the first differences in net transfers occur as follows.

| First differing active write | 4 | 6 | 7 | 9 |
| --- | ---: | ---: | ---: | ---: |
| Pairs | 160 | 48 | 12 | 36 |

All **376** changed edges at those first differences had score
zero. In pp, assignment 00, at write 4, home 33 meets 35, 13, 74.
It loses a unit to 13 before gaining one from 74. With the other
ballot it meets 35, 74, 13. When it meets 74 both are still single
and no unit passes. The measured contact words already differ on
write 1. Even some hand signs differ at 3. What remains fixed is
every net gain by edge, closing load and closing meter through 3
and the opening offers and loop readings through 4.

Append one measured bit to the exterior report. Set $b=1$ if
home 0 ranks below 3 in the ballot and $b=-1$ otherwise.
This separates all 512 assignments. Use weights $(1+zbs)/512$.
For every fixed cap setting and release mask the two weights add
to $2/512$ identically. The complete joint distribution of all
those unchanged readings is therefore constant. The ballot
marginal is also fixed. Its correlation with the setting changes.

The [512 settlements](ballot.py) give 40 distinct terminal labels.
The mean label slope is **1.203125**. The entropy slope is
**0.1019319404** nats per unit z. With the ballot bit included in
the inside answer it is 0.1235059762. For the paired destinations
it remains zero. The [Lean calculation](Balance.lean) checks the
40 integer rows, both totals of 256, the strict product inequality,
the positive derivative and cancellation with openness. Its
input is the counted table. The Python tests tie every row to
the receipts and an independent count checks the product.

## Implication for a physical reconstruction

If these variations are admitted at fixed proper volume, this
clock entropy is the appropriate entropy, and the calibrated
area ceiling is saturated, [stationarity](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
(`saturated_ceiling_on_fixed_volume_path`, paper
`thm:record-stationarity`) requires $S'+\eta A'=0$.
**Any fixed function of the unchanged distribution above has
zero derivative.** That includes nonlinear estimators. At least
one identification fails. No choice of finite price can rescue
this combination.

There is no measurement of constant proper volume here. An area
reader using later comparisons or ordered contact information,
another inside report, or different physical variations remain
possible. An independent rim measurement on that same family
could decide more. Even [perfect central diamond counts](../nested_volume/RIM.md)
can leave that measurement open. The finite stock result alone
gives no attraction, Einstein response or inertial mass.
