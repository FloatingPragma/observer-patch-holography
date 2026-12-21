# Can a price reach a distant clock?

This is a [funded follow-up](RETURN_PLAN.md) on Duet Alternating. The final law remains open. **Every distant home sees a deficit during the return. When a payment stays still, the deficit stays at its holder.** A passing payment and a stationary gravitational field give different predictions here.

## 1 · Substrate

[The controller](returns.py) gets the original collector's clock count and the calibration, without its sign. For each charged classification it releases one half from home 17 on a fresh replica with the same uniform background. All other trials contribute zero. Home 17 is furthest by contacts from 5. This route and funding are supplied. It is a separate payment on a matching preparation. It does not identify a persistent particle or show autonomous production of a source.

Use the same half repeatedly. A holder picks one of its three neighbours uniformly and repeats this ordinary request until it pays. Before each choice the twenty homes ask 12,288 questions each in full sweeps of the stable pentagons. The register gives the exact binomial count of ready answers in the upper sector. Stop on first arrival at 5. Refund the bank by shortest paid steps outside the survey, publish the records and check the balances. All waits on both legs remain in the [journal](returns.json.gz).

| Uniform extra halves | All source trials | Funded returns | Steps with surveys | Payments including refund | Waits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 98,304 | 1,223 | 41,890 | 48,005 | 3,073 |
| 16 | 98,304 | 863 | 29,815 | 34,130 | 26,102 |

## 2a · Observer measurements and effective fields

Each home knows the number $T$ of surveys between the start and stop messages. These are counts of the observer's own complete sweeps. No duration is assigned to the intervening requests. If the holder was there on $v_i$ surveys, the expected ready total at home $i$ is

$$
m\big(pT-(p-p')v_i\big),\qquad m=12288.
$$

Here $p$ and $p'=p\exp(-1/64)$ are the specified upper probabilities at this background. The inference uses those calibrated instrument probabilities. Replies use separate draws from the choices and gates. They preserve the upper ray. Conditional on the path the total is a sum of independent Bernoulli counts. Use the [same mean bound](../duet_transit/INFERENCE.md) with forty comparisons. [The reader](potential.py) inverts it before using the routes. Compare [all forty intervals](potential.json) with the receipts. They cover all forty observed visit counts.

At both backgrounds all fifteen homes at least two contacts from 17 other than the stop exclude zero visits. An immobile payment fails. An equal number $T/20$ at every home fits zero of twenty intervals at the lower background and ten at the higher. All visits remain in the calculation. Conditioning on a successful arrival by an early deadline would give a different clock profile.

## 2b · Observer comparison

The uncharged trials have no exposure. For any one funded return let $P$ average the three neighbours and $L=I-P$. Count visits before absorption. A departure at $i$ contributes an expected third of a visit to each neighbour unless that neighbour is the stop. Each donor has the half to spend and both readiness probabilities are positive. Retrying preserves the chosen neighbour, so it leaves this step law unchanged. There is a positive probability of reaching 5 within five paid steps from any home. The mean is finite.

The vector $v$ of expected visits therefore solves

$$
Lv=e_{17}-e_5,\qquad v_5=0 .
$$

Indeed the source adds the first visit and summing the equations fixes the missing entry at the stop. The graph is connected, so the grounded operator has no null vector. In order of contact distance from 17 the values are $3.5,2.5,2,1.5,1,0$. They give 35 surveys per funded return in expectation. They predict **unit outward sum** through each of the five nested cuts. Sum $(v_i-v_j)/3$ over contacts from inside to outside. The interior contributions cancel and the cut encloses 17 but excludes 5.

For a separate check on the random paths let $G$ invert $L$ off 5 and extend by zeros. At a home $i$ other than the stop the probability of at least one visit is $h=G_{17,i}/G_{ii}$. Conditional on a hit, restarting at each visit gives a geometric count on the positive integers with mean $G_{ii}$. This also proves the hitting formula by conditioning the mean on the first hit. For $b=1/G_{ii}$ the moment generating function per launch is

$$
1-h+h\frac{b e^t}{1-(1-b)e^t}.
$$

Raise to the number of funded returns. Apply two Chernoff bounds at tail probability $0.01/80$, optimizing on a fixed grid within the convergence interval. All forty visit counts lie inside the prediction intervals. These bounds condition on the number of triggered releases. The clock and walk comparisons together have at least 98% simultaneous coverage under the stated instruments.

| Cut after layer | Clock estimate per return, background 0 | Background 16 |
| --- | --- | --- |
| 0 | 0.994 (0.861–1.126) | 0.825 (0.269–1.380) |
| 1 | 1.027 (0.764–1.289) | 1.210 (0.100–2.320) |
| 2 | 1.018 (0.757–1.280) | 0.849 (−0.260–1.959) |
| 3 | 0.954 (0.694–1.214) | 0.873 (−0.237–1.982) |
| 4 | 0.973 (0.843–1.102) | 0.956 (0.401–1.511) |

These intervals propagate the clock uncertainty for the **realized** visits. They do not include path sampling uncertainty. In particular two cuts at the higher background admit zero. The predicted mean outward sum per original release is the probability of triggering the controller. It depends on the stop and on which trials the external bank funds.

A discrete Poisson relation for integrated visits follows here from transport and the absorbing reference. The same relation holds for an ordinary random payment with no gravitational dynamics. There is no independent measurement of shell area, proper distance, elapsed time or attraction to a body. [The stationary test](SOURCE.md#2b--observer-comparison) has zero exterior sum and still fails.
