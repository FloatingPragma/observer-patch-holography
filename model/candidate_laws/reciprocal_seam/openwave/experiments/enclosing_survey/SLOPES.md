# Can the same optical patch balance two observers’ records?

Observer 59 sees which contact is closed. Four local renewals can leave the original load at 58 ambiguous. On the fifth renewal the two matched preparations give different answers. Both observers looking at the marked optical face agree on its area throughout. **What the observer can reconstruct changes the entropy response to the same preparation.** This matters because the [shared source theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) uses the first variation of the whole regional record and a common area calibration.

[Journal access](../../row_26/operational_coarea/consensus_code/visibility.md) · [Exact calculation](slopes.py) · [Three controls and the calibrated transfer](slopes.json) · [Lean proof](RecordSlope.lean) · [Independent entropy differences](test_slopes.py) · [Price bounds and galaxy comparison](PRICES.md)

## Fix the records before evaluating the first law

Use the same heralded comparison as the [optical aperture](../../row_26/operational_coarea/consensus_code/README.md). The mask $K$ specifies which of three gateways is closed. Write $x=P(K=0)$ after acceptance and take the ordinary reference $x=1/15$. The marked mean area in measured pilot units is $2-x$. Stocks $B,C$ denote the two opening letters at 58 and 56. The receiver sees a spare load at its first renewal, both opening loads by its fifth and the same load information through the seal. The two signed electric readings and the full sharp letters are independent diagnostics on matched copies. A version counts a local journal update. It measures no duration.

At the reference the 105 accepted words are equiprobable. For a retained record $j$ with $n_j$ possible completions the reference probability is $n_j/105$. The exact first variation along a normalized preparation change is
$$
 dH=-\sum_j dP_j\ln(n_j/105)=-\sum_j dP_j\ln n_j.
$$
This gives the modular response on that alphabet. The [information price](PRICES.md) is a different quantity. It starts at second order in the displacement. Equal prices can accompany unequal entropy slopes.

Use the calibrated stock tickets which preserve both charge distributions and mean regional work **within each mask**. All four panels give the same partitions and information prices. For this change the responses per unit increase of $x$ are

| Retained information | Letters | Exact entropy slope | Nats per pilot area lost |
| --- | ---: | --- | ---: |
| Closed gateway | 3 | $\ln7$ | 1.945910 |
| First through fourth load journals | 9 | $\ln7-(225/1568)\ln5$ | 1.714964 |
| Fifth load journal | 21 | $(685/1568)\ln5$ | 0.703103 |
| Gateway and both charges | 21 | $(4\ln2+3\ln3)/7$ | 0.866918 |
| Fifth journal and both charges | 55 | $(3/7)\ln3$ | 0.470834 |
| Both sharp letters and gateway | 105 | 0 | 0 |

A load-one report leaves five choices. After the charge reading, only the three colours with charge $+1$ in thirds remain unresolved. Thus $n_j=3^{N_+}$ on the 55-letter record, where $N_+$ counts those charges on the two original stocks. At fixed conditional charge laws its mean is $(3x+6(1-x))/7$. The result $dH=(3/7)\ln3\,dx$ follows for every such tilt. It is strictly less than a quarter of the gateway slope because $3^{12}<7^7$. Even choosing a free common area coefficient, at least one of the gateway and 55-letter balances must miss by at least **0.737538 nats per unit change of x**. This is a constraint on requiring both records to balance the very same marked area.

## Keep the pooled charge distribution fixed

The calibrated intervention changes the charge distribution after pooling the accepted masks. To remove that ambiguity, start with seven tickets for each ordered pair $(B,C)$ before drawing a mask. Use the same stock bank for every mask. For the plus bank add two tickets at $(0,0)$, remove six at $(4,0)$ and add three at $(4,4)$. For the minus bank reverse those changes. Letter 0 is vacant and 4 is a neutral upper single. The inputs can be correlated.

Each bank has **735 accepted tickets** across the three masks. The total numbers offered are 1,032, 1,029 and 1,026 for minus, ordinary and plus. The small-area counts are 47, 49 and 51. The mean regional work stays at $8273/504$ in the independently calibrated eight-contact units. The joint charges and the mean number of singles among the two opening letters agree on the accepted trials. The populations and work within individual masks may vary. This control differs from holding the unselected input bank fixed.

In order $(0,0),(0,4),(4,0),(4,4)$ the accepted multiplicities per ticket are $(3,3,2,2)$. The summed regional prices multiplied by eight are $(1065,525,372,34)$. In this four-pair class the direction $(2,0,-6,3)$ is unique up to scale at fixed acceptance count, total single count and regional work. The [Lean control](RecordSlope.lean) solves the constraints and proves cancellation of the first variation on the fifth load journal. The changes $6,-12,6$ multiply counts of one, five and twenty-five completions respectively. The 55-letter record also gives zero since the positive charge count is fixed. These are derivative statements. The finite optical change is $-4/735$ pilot hexagons between the extreme banks, with the same nonzero gateway response at the reference.

## Consequence for a gravitational interpretation

The survey measures the marked area independently of the retained labels. If an instrument treats the gateway as the whole relevant regional record, it passes this local first-variation test with $\eta a_{\rm hex}=\ln7$. A reader keeping both original loads has a preparation with zero entropy slope at the same nonzero area change. On this control no positive area price works for that reader without a further term. Counting every trial gives mean marked area $5/3$ for all these priors. None of these comparisons establishes which ensemble supplies a stationary proper volume. To predict a field, identify that ensemble and survey, the ordinary subtraction and the source in the moving frames independently. A choice by the smallest rotation residual would use the answer to choose the record.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey.slopes --verify
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/experiments/enclosing_survey
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/enclosing_survey/RecordSlope.lean)
~~~
