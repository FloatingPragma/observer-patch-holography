# Can an exterior pair predict an entropy change?

[Hinge Votes](README.md) · [Plan and follow-up](STOCK_PLAN.md) · [Record weights](WEIGHTS.md) · [Counting](stock.py) · [Comparison](coincidence.py) · [Checks](test_stock.py)

**On Level 2 the coincidence rate of homes 53 and 129 predicts a first change in the entropy of home 15.** Every home separately sees the same distribution of its complete journals through version four. Eight homes can distinguish the preparations at version five. All hand readings keep their distribution. This comparison uses complete reports, including the signs.

The experiment holds fixed the total launch square and the set of contacts. Proper volume, a measured area and the identification of a stress source remain open. The final law remains open.

## 1 · What is fixed

Use the [native journals](INTERFACE.md). One incident home reads a corner mark $c_v$ as the absolute value of its own corresponding diagonal word less two. The other incident homes can check it. Count the five or six homes touching the corner as $d_v$. From all first reports the combined launch square is

$$
P=\sum_h5\sum_{v\in h}(2+c_v)^2=60N+25Q,\qquad Q=\sum_v d_v c_v .
$$

Here $N$ counts homes. The unrounded [reflection and routing](README.md) conserve this square. The constraint uses only the exact first integers. No subsequent rounding enters it. It is a choice of ensemble. There is no calibration of this square as energy.

Give each opening side one independent fair bit, condition on the announced $Q$, and keep the tree, chart and instruments fixed. The [counting argument](WEIGHTS.md) makes the legal settled signing uniform and independent of the marks. All even masks of the given weight occur equally often. On Level 0 use $Q=10$, which requires two fivefold marks. On Levels 1 and 2 use $Q=12$, which requires two sixfold marks.

## 2a · Predicting the next page

A receiver through version $k$ has the first reports of the homes at most $k$ contacts away. Together they give the marks in those homes and their immediate neighbours. The reader knows the chart. If there are $u$ eligible corners still unseen and $j$ marks left, each such corner has probability $j/u$ of being marked. The answers are dependent. Every possible set of $j$ unseen marks has probability $1/\binom uj$.

At one fixed signing per level, prepare **every pair** by reversing the tree prescription, then run settlement and delivery on the whole sphere. Home zero predicts each new corner before opening the page, including its initial predictions from the declared total. Its reader uses the general weighted count in [the calculation](stock.py). The [receipt](stock.json) checks every probability against the number of positive outcomes and every distinct prefix against the predicted number of complete placements.

| Level | Pairs | Corner predictions | Predicted zero | Predicted one | First version that distinguishes all pairs |
|---:|---:|---:|---:|---:|---:|
| 0 | 66 | 792 | 153 | 0 | 2 |
| 1 | 435 | 18,270 | 8,668 | 2 | 7 |

For example, the Level 1 forecast $2/25$ occurred 900 times with 72 marks. These are counts in complete finite populations at the chosen signings. The public total carries information. Without it, under fair openings and just the parity constraint, each mask costs $V-1$ bits for $V$ corners. With it the whole mask costs $\log_2 66$ or $\log_2 435$ bits respectively. The saving comes from conditioning. The held readings do not establish that the unconditioned law favours this total.

## 2b · Counting the outside once

Take home 15 on Level 2 through version five. This means 46 first reports and all the waves, signs, copies and dials in that prefix. As exterior take the other origins' first reports. The joint record distinguishes all openings in this sector. The inside already sees 45 corners. Of the 150 sixfold corners, 108 remain unseen. The [sign count](WEIGHTS.md) gives exactly $2^{256}$ extensions of each permitted partial signing. For $m$ visible marks each possible inside record therefore has

$$
d_m=2^{256}\binom{108}{2-m}
$$

distinct exterior completions. There are $Z=2^{319}\binom{150}2$ joint records. At the reference each inside record $i$ has probability $p_i^*=d_{m(i)}/Z$. By the [joint record identity](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2221-L2237), for any distribution on this support,

$$
S(p)+K(p)=\ln Z-D(p\Vert p^*),\qquad K(p)=\sum_i p_i\ln d_{m(i)}.
$$

This proves equality at the reference and $\dot S=-\dot K$ for every differentiable two-sided reweighting there. It establishes the full boundary in the counting sense. The [unconstrained reference](PATCH_CLOCK.md) gives a constant number of completions instead.

### A test of the source

Use the signing from pilot 14170962. Move the two marks without changing the total. Count inside square above the unmarked value and its first moment using contact distance from 15. The last column gives the first wave change there compared to the first row.

| Corners | Exterior mask choices | Inside excess square | First moment | First change |
|---|---:|---:|---:|---:|
| 159, 160 | 5,778 | 0 | 0 | Reference |
| 102, 160 | 108 | 150 | 225 | 0 |
| 42, 160 | 108 | 150 | 525 | 1 |
| 46, 160 | 108 | 0 | 0 | 5 |
| 102, 42 | 1 | 300 | 750 | 0 |

All dials agree throughout. Corner 46 touches homes at distances 6 through 8. Its mark enters through a boundary report. Every individual launch square of the 46 inside homes agrees with the first row, yet transferring probability from the first to the fourth row gives entropy slope $\ln(5778/108)$. Thus **no function of just those inside launch squares** supplies the entropy derivative for every transfer. Corners 102 and 42 have all six incident homes inside. Their sorted distances increase strictly in every entry on moving from 102 to 42. A strictly decreasing radial weight of inside launch square would distinguish them. Their entropy prices agree exactly. This tests that identification on this chart. It gives no exclusion for a different source or physical ruler.

### A variation no earlier individual journal sees

The [follow-up](coincidence.py) selected four sites by the chart before reading their waves. Write $(a,b,c,d)=(14,56,24,23)$. Keep the signings uniform. Starting at probability $1/M$ for each of $M=\binom{150}2=11175$ pairs, add $t$ to each of $ab,cd$ and subtract $t$ from each of $ad,bc$. Both signs of $t$ are allowed for $|t|<1/M$.

Every individual corner has unchanged odds. For each home through version four the visible set contains at most one member of each of the four affected pairs. A mark becomes visible one version before the distance to its nearest incident home, with zero the earliest version. The [chart check](coincidence.py) tests the four exclusions at every home. The two positive placements and the two negative placements therefore give the same multiset of restricted masks. At each fixed signing these determine the entire prefix, including all waves. The two distributions of each such journal coincide. A joint comparison can still detect the change.

At version five the affected homes are 2, 5, 13, 14, 15, 33, 34 and 35 on both tested signings. Home 15 now sees $a,b$ and neither $c$ nor $d$. Its four affected classes have exterior mask counts $1,5778,108,108$ in the order above. Homes 53 and 129 can read $c$ and $d$ from their respective first diagonal magnitudes. Their individual frequencies are unchanged. The change in their coincidence probability $p_{cd}$ is exactly $t$. Thus for this variation, in nats,

$$
\dot S_{15}=\ln\!\left(\frac{108^2}{5778}\right)\dot p_{cd}
=\ln(216/107)\,\dot p_{cd}.
$$

This is an ensemble prediction. A single coincidence does not measure a frequency. The homes compare records after delivery. No simultaneity or early warning is assumed.

There is also a finite error bound. Group by visible mask. The sign distribution in each group stays fixed. The four reference masses are the four counts divided by $M$. From $\ln x\le x-1$ the remainder satisfies

$$
0\le t\ln(216/107)-\Delta S
=D(p_t\Vert p^*)\le Mt^2(1+1/5778+2/108).
$$

At $t=\pm1/(4M)$ this is less than $|t|/2$. The [independent check](test_stock.py) enumerates all 11,175 placements on the chart and bounds both entropy differences by interval arithmetic. The sign reverses with the transfer.

**No sum of functions of single homes' journals through version four can give this first variation**, even with different functions at every address. Every term would have unchanged expectation. A correlation of two earlier readings suffices in this test. Any claim that this variation is allowed at fixed proper volume needs a separate volume measurement. A moving regional clock, stress, the conversion from openness to area and the curvature response have yet to be established.

## Replay

The [population receipt](stock.json) hashes the concatenated binary [page digests](INTERFACE.md#replay) in increasing pair order. The [coincidence receipt](coincidence.json) gives digests for the four placements in order at each of two signings. Pilot seeds 14170960 plus the level and 14170972 select signings. The intervention fixes the marks by changing openings before repair. All releases use Hinge Votes in OPH.

~~~sh
python -m model.candidate_laws.hinge_votes.stock
python -m model.candidate_laws.hinge_votes.coincidence
python -m pytest -q model/candidate_laws/hinge_votes/test_stock.py
~~~
