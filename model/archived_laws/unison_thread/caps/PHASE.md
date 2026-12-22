# What did home 11 measure when a hand crossed the changed edge?

**A shift predicted from six preceding electrical advances changes
the fraction of positive signs from 1/192 to 31/192.** This is a
local electrical response on one selected route. The three lowest
angular modes alone predict only 0.61% positives in the second arm.

[Matched comparison](README.md) · [Original forecasts](phase.json)
· [Repeat plan](REPEAT_PLAN.md) · [All outcomes](repeats.json)
· [Scores](counts.json) · [Mode comparison](modes.json)

## 1 · The selected path

Start 1581103 has ordinary offers and the [conditional cap
opening](PLAN.md). We chose it after inspecting the original
signs. In pp and pm the partners of home 11 on write 7 are 8,
10 and 9. Its contact words are 28, 12 and 40. At the second
contact 11 is empty, 10 is single and the hand passes from
10 to 11. The original signs differ here. Visits first differ
at write 8, later gains at 9. The two settlements reach consent
after 25 and 9 active writes respectively. We compare their common
measurements on the origin clocks, $\pi/(6\log3)$ per write.

## 2a · Prediction and replication

The [decoder](phase.py) takes the actual delivered settings
through 7. The difference in gain on edge 68 at 1 is −2.
The relative phase at the crossing changes by
$6(-2)(1/3)(1/3+1/2)=-10/3$ radians. Applying just this factor
to the first prediction agrees with the second full calculation
within $9\times 10^{-16}$ on the hand coordinates. This uses
the native charge convention, the two blocks and the original
clock. The predicted positive fractions are 0.003686 and 0.167561.

We fixed those numbers and the repeated protocol before the new
draws. [Every repetition](repeat.py) runs from the opening through
consent. The only extra variation is fresh randomness for the hand
measurements at all homes. All non-hand reports must match the
chosen settings. Deliveries at 0, 11 and 79 verify the same active
sign on 11's write 7. The two original signs are excluded.

| Preparation | Plus | Expected | Two-sided binomial probability | Log ratio over interchanged forecast |
|---|---:|---:|---:|---:|
| pp | 1 / 192 | 0.708 | 0.508 | 30.51 |
| pm | 31 / 192 | 32.17 | 0.923 | 89.39 |

Both log ratios exceed $\log400$ with adverse $10^{-7}$ probability
padding. The two-sided Fisher comparison with equal probabilities
gives $4.46\times10^{-9}$. This checks a selected pair of conditional
response distributions. One release remains one sign in any
particular history.

## 2b · What carries the difference?

As a follow-up, project the change of first gain $\delta$ onto
the three measured gradient columns, $\delta GG^\top$. It contains
3.171% of $\|\delta\|^2$. Use these components separately in the
same phase formula. The [alternative predictions](modes.py) keep
the original pp path fixed. They are detector comparisons. No
altered simulation supplies any answers.

| Contribution retained | Edge 68 | Predicted pm fraction | Observed log advantage of full response |
|---|---:|---:|---:|
| None | 0 | 0.003686 | 89.39 |
| Three lowest | −0.06342 | 0.006141 | 73.96 |
| All other modes | −1.93658 | 0.170764 | 0.034 |
| Full change | −2 | 0.167561 | Reference |

The first two omissions have substantial consequences. Omitting
just the three lowest modes has almost none at this precision.
This reading cannot establish that those modes mediate the
response, supply a radial coordinate or change a remote clock.
