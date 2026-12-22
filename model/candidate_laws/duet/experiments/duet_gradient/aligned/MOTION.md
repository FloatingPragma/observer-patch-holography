# Does the sign move towards the slower clock?

**The faster receiver wins more often.** This is an exact consequence of the two personal approvals in Duet Gradient with aligned clocks. Changing how the source sets those rates cannot reverse the prediction while the faster side remains the faster side. The final law remains open.

The clock predictions are conditional on Duet’s supplied Born probabilities and measurement updates.

[Plan](MOTION_PLAN.md) · [Rule](law.py) · [Releases](motion.py) · [Direction reader](direction.py) · [Independent check](test_motion.py)

## 1 · Substrate

On the complete level 0 sphere place opposite signs at 5 and 19 and supply one spare half each at 5, 1 and 15. Start with upper hands. Send 72 additional spare halves from 0 to 6 and publish, or send them in the reverse direction. Control preparations have the identical final funding already in place. There is no change in the price at either destination from its own reserve between those preparations.

On face 5 collect 64 questions before release. Both possible receivers 1 and 15 answer each one. Keep every wait. Use ordinary random proposals to the first change of inventory or writing. Both a cancellation and any successful payment compete with a departure. The two receiving tags on an odd comparison distinguish a move from a hold. After the first change the controller completes the comparisons and reverses the movement or payment before cancellation where necessary.

## 2a · Observer measurements and effective fields

### A restriction on the whole class of two-approval rules

Until the first change, the upper sector persists, personal probabilities are constant and every approved contact leaves the comparison field unchanged unless it ends this interval. Write $p_i$ for the ready probability at home $i$. For a departure from 5 to either $j=1$ or $15$ the chance on the next proposal is

$$
h_j=\frac{0.65}{30}\,\frac12\,p_5 p_j.
$$

The proposal must be a load comparison on that particular contact, the ballot must move the sign and both hands must agree. Either orientation gives exactly one moving ballot. The reserve test accepts both alternatives. Before the first change the same hazards hold after every previous hold and wait. Thus with $H$ the total chance of any change, the chance that this departure occurs first is $\sum_{n\ge0}(1-H)^n h_j=h_j/H$. In particular

$$
\Pr(15\mid\text{departure})=\frac{p_{15}}{p_1+p_{15}}.
$$

The ratio also follows without counting proposals. At each surviving comparison the two probabilities have the same ratio, so summing over the mutually exclusive prefixes preserves it. A common starting rate, a common offer weight and any other competing first outcomes drop out. This reasoning covers any alternative memory giving the same personal rates under the same eligibility, equal ballot weights and product approval. With matched opportunities, restricting either direction by additional refusals independent of destination cannot reverse it.

For the transfer from 0 to 6 the [stationary comparison](README.md) gives $\phi_1=72(11/60)$ and $\phi_{15}=72(27/60)$. Their difference is 19.2 halves. The ratio $p_{15}/p_1$ is $\exp(-0.6)$. Thus 15 receives about 35.43% of departures, rising to 64.57% when the payment is reversed. Either control gives 50%. The [independent calculation](test_motion.py) enumerates every load, reserve and face ballot and sums actual approval probabilities for the changing branches. It checks both orientations and the untouched upper sector after a hold.

## 2b · Shared readings

The reader uses only the two face words for its forecast. The direction check then uses the first changed contact. Each of the twenty homes receives the participant reports. The first movement on this graph tests a specific proposal for an attractive response. No calibration has established physical rest or equal proper ranges for these two exits.

A change in memory alone cannot make the measured slower receiver win under these hypotheses. For unequal per-branch opportunities $b_j$ the odds become $b_{15}p_{15}/(b_1p_1)$. Favouring the slower side in the forward comparison would require $b_{15}/b_1>\exp(0.6)$ or a change to an assumption behind this product. Supplying such a preference would make its direction an input.

### What the homes reported

| Preparation | Answers at 1 and 15 | Predicted fraction to 15 | To 1 | To 15 | Cancellation | Payment | Observed fraction interval to 15 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 to 6 | 41044, 22693 | 0.3496 to 0.3625 | 244 | 132 | 364 | 284 | 0.2712 to 0.4372 |
| 6 to 0 | 22479, 41106 | 0.6400 to 0.6529 | 128 | 222 | 397 | 277 | 0.5445 to 0.7180 |
| Opening funds at 6 | 7739, 7753 | 0.4959 to 0.5050 | 23 | 19 | 56 | 30 | 0.2118 to 0.7101 |
| Opening funds at 0 | 7774, 7732 | 0.4942 to 0.5031 | 24 | 24 | 62 | 18 | 0.2644 to 0.7356 |

The first column of counts gives personal ready answers out of 65536 each on the first two rows and 8192 each on the controls. Both forecast and outcome use exact binomial bounds with each tail 0.01/24 across the twelve proportions. Restricting the direction comparison to departures gives binomial trials conditional on their number because the two orientations have the same odds. The controls retain a tie. The other endings stay in the table.

In the two transfer preparations the slower home received 260 of 726 departures, or 35.81%. Counting the two sign orientations separately gives 130 of 363 and 130 of 363. The planned one-sided exact probability under equal odds is $9.34\times10^{-15}$. This bounds the tail under any common preference for the slower side of at least one half. It tests direction given departure. A [packet can still have an inward current](../../duet_joint/front/README.md) in the separate Joint experiment. That comparison counts both ways across a contact. The two measurements answer different questions.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). The [2304 Linux releases](motion.gz) have decompressed SHA-256 `1923eab022f905bbf5be2f57d024fd5fffc5c9e54cc31a27d4176061b39944e9`. Each row keeps the face word, the reported ending and a digest over the twenty length-prefixed books. Windows independently reproduced those fields and the delivery digest at indices 0, 1, 2, 3, 7, 23, 37 and 96 in each preparation. Every face approval waits for all its participants, so the complete replay can take over an hour.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.motion 8
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.direction
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_gradient/aligned/test_motion.py
~~~
