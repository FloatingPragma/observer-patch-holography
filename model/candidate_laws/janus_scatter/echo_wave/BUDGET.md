# A full information budget at one contact

**Janus Scatter · echo experiment · 2a and 2b.** For a reader at a three-way junction the ideal echo law maximizes the entropy plus twice the mean number of transmitted signs. Another reader keeps one additional report from the same words. Its coefficient is **three**. A neighbour can count the transmissions without reading either steering report. This gives a finite information balance. Identifying a physical boundary and measuring its area at fixed proper volume remain open. The final law remains open.

[Plan](BUDGET_PLAN.md) · [Sender access](budget_panel.py) · [Two readers](budget.py) · [Counts](budget.json) · [Checks](test_budget.py)

## 2a · Which messages does the reader keep?

At the first transfer take any home as the junction. At home 0 on 20 homes, for example, the inside neighbour is home 1 on slot zero. Homes 5 and 2 occupy the other slots. Write $x$ for the three opening signs arriving at the junction, $y$ for its sharp departures and $G$ for its action. The [echo comparison](README.md) gives a reversal with probability $1/5$ and either cyclic turn with probability $2/5$ each, independently of $x$.

The first reader keeps $(G,x_0,y_1,y_2)$. Write $C$ for the number of inside signs routed outside. On reversal $C=0$ and all three recorded signs are independent. On either turn $C=1$ and one outside sign copies $x_0$. With fair inputs and a disclosed route, the mutual information between $x_0$ and the two outside signs in bits equals the mean of $C$. For other inputs $C$ counts paths and can overstate the information sent.

The second reader also keeps the outward second sign at the steering slot. A turn already specifies this sign. On reversal it is an independent fair sign because the test compares the two second signs for equality. Both readers use reports that reach the neighbours. Retaining the extra report leaves all transmissions unchanged.

| Reader | Reversal words | Probability per word | Turn words | Probability per word |
| --- | ---: | ---: | ---: | ---: |
| Action and three signs | 8 | 1/40 | 8 | 1/10 |
| Also the outward second sign | 16 | 1/80 | 8 | 1/10 |

Write $(k,Z)=(2,40)$ or $(3,80)$ respectively. The table gives $P_*(w)=2^{kC(w)}/Z$. For **any** distribution $P$ on the same allowed words, in bits,

$$
H(P)+k\,\mathbb E_P C=\log_2 Z-D_2(P\Vert P_*) .
$$

Here $D_2$ denotes relative entropy with logarithms to base two. It is nonnegative, with equality only at $P_*$. This proves saturation for the ideal echo preparation. Along every two-sided differentiable change in probabilities through that preparation the first variation is zero. At fixed turn probability $p$ the highest entropies are $3+h_2(p)$ and $4-p+h_2(p)$ by uniformity within each class, where $h_2$ is binary entropy. Their slopes at $p=4/5$ are $-2$ and $-3$. A common rate fails even infinitesimally for a variation with changing $p$.

The bound adds over a fixed list of junctions, by applying the same identity to the product reference. Equality requires the product distribution. On the first transfer, even if the steering slots share earlier reports, conditional on the openings the fresh action and selected second sign have the same probabilities at every slot and are independent across homes. The incoming sign triples are disjoint groups of independent fair signs. This establishes the product reference for one appointment. Later appointments need a separate check.

## 2b · An independent way to read a crossing

The inside sender knows its own opening. At its second receipt it gets the junction's three departures and the other two neighbours' forwarded openings. On these charts the other neighbours are at distance two from the sender. The [exporter](budget_panel.py) checks this access for every junction in each service before discarding the forwarded copies. Without seeing the action or the pair that chose it, the sender can calculate

$$
\prod_{i=0}^2 x_i y_i=2C-1 .
$$

A rotation preserves the triple product. Negating the triple changes its sign. The positive control keeps every route but drops negation, so this detector always reads plus there. All 20,480 junctions per service passed these exact comparisons.

The sender can instead keep just $x_0$, the returning sharp sign $z=y_0$ and its own next fresh B verdict $b$ on that contact. On a turn the return is independent of $x_0$. On a reversal it is $-x_0$. Hence $\mathbb E[x_0z]=p-1$ and $\mathbb E[x_0 b]=(p-1)/\sqrt5$. The positive control reverses both means. The fresh verdict tests the probe response. Given the sharp return it adds no independent knowledge of the route.

Compute both products before sorting on whether the selected second sign changed in the echo. If it changed, the junction must turn. Otherwise the independent failed return has probability $2/5$, giving turn probability $3/5$. These are conditional ensembles. The sorting label is external to both entropies.

| Second sign | Count | Turns | Reversal sharp | Reversal B | Positive sharp | Positive B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Same | 10100 | 6093 | −.39050 | −.18297 | .40297 | .16970 |
| Changed | 10380 | 10380 | .01175 | .00212 | .01175 | .00212 |

All 51 [planned comparisons](BUDGET_PLAN.md) cover their forecasts. The 40 word frequencies and the changed fraction have half-width at most .01502. For the two conditional turn fractions it is at most .02138 and for the eight conditional products .04276. These are simultaneous 99 percent Hoeffding intervals conditional on group sizes for the grouped comparisons, under independent ideal openings and fresh probes. Each product uses a distinct terminal probe. The two services, readers and products need no independence from one another. The exact probabilities above come from the law. Finite frequencies test the sampler.

## What this says about the gravity premise

The [stationarity theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) asks for a full budget on a fixed proper-volume path. Here the fixed object is a contact list. The independently readable crossing count measures a feature of a communication channel. A claim that these contacts measure physical area would need an independent ruler, volume comparisons and a physical criterion for choosing the reader. The same delivery books alone allow both rates. The positive control also shows why the parity instrument needs calibration.

## Replay

The first 1,024 openings from 54400000 on 20 homes use the ordinary corrected echo and the positive control. The [two implementations](release.py) compare all entries, including the last receipt. The saved counts include digests of the full journal hashes and the exported packets. Set OPH_REPLAY_KERNEL as in the [survey](RETURN.md#replay).

~~~sh
set -o pipefail
d=model/candidate_laws/janus_scatter/echo_wave
p=model.candidate_laws.janus_scatter.echo_wave
out=$(mktemp -d)/settlements
python -B -m "$p.budget_panel" "$OPH_REPLAY_KERNEL" "$out"
python -B -m "$p.budget" "$out" | diff "$d/budget.json" -
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_budget.py"
~~~
