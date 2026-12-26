# Can separate calibrations miss a failure of the joint clock?

Two ways of reusing the opening comparisons give the same reading on **every single sharp question** of either hand. A product of two delivered signs separates them. The correlated preparation cannot be stationary under the two proposed turns.

[Plan](PAIR_PLAN.md) · [Service and reader](pair.py) · [Reconstruction](reversal_trial.py) · [Counts](pair.json) · [Exact tests](test_pair.py)

Experimental Janus Balance, OPH-09. Janus is the reference candidate and the final law is unknown. Use the first hand $(0,1)$ and the **undiluted** second hand $(0,1,8)$. Their principal modular intervals differ. This tests a prerequisite for a shared clock, with no attempt to set a common rate.

## 1 · What is available at opening

The [ordinary opening](JOINT.md) compares a second input on one of six axes or on one of fifteen pairs. The probability of using two is $D=(3\sqrt5-5)/2$. It then compares a uniform first input once. Call this last private answer $b$. With a positive answer use direction 4 on hand A, otherwise 5, as in the [test with a recorded label](TAG.md).

For any aim of the second input and any choice of turn index, exactly half the first inputs give each answer. Pairing opposite directions shows that the announced turn, the private answer and the masked public answer are jointly uniform even conditional on the aim and the axes used to obtain it. The [enumeration](test_pair.py) checks all twelve aims, twelve inputs, four indices and two masks. Consequently neither the first public packet nor its copies disclose the axes used. Uniform independent first inputs are essential. Conditioning also on the next answer preserves this distribution since its inputs depend only on public packets and fresh tickets.

Let hand B use direction 7 on rejection and 1 otherwise. Use the predeclared sets of axes in the plan. Unoriented axes have representatives 0, 1, 4, 5, 8, 9. In the independent preparation the rejected draws consist of two singles and four pairs. Therefore

$$
\Pr(B=1)=(1-D)\frac46+D\frac{11}{15}=s,
\qquad s=\frac{1+1/\sqrt5}{2}.
$$

In the coupled preparation a positive $b$ always accepts. A negative $b$ rejects four singles and eight pairs, giving acceptance probability $(1-D)2/6+D\,7/15=1/\sqrt5=g$. Averaging over $b$ gives $s$ again. These assignments are design choices for producing the two marginal readings. Their joint prediction uses no fit.

## 2a · Why the covariance has to vanish

Work at a fixed public history before either measurement. Remove the common sign $d$ from the two inputs. Assume mixtures of pairs of ordinary direction resets with product responses to independent local questions. Require A's marginal $m=(u_4+u_5)/2$. The [edge bound](TAG.md) forces equiprobable directions $m\pm e$, where $e=(u_4-u_5)/2$. Let the two conditional mean directions of B be $z\pm f$. The covariance matrix of the two vector responses is then $e f^\top$.

If a joint reference is stationary under the two local rotations $U,V$, its covariance must satisfy

$$
e f^\top=(Ue)(Vf)^\top.
$$

For $f\ne 0$ the two column spaces would coincide. But $e$ is perpendicular to the first axis and $U$ turns through an angle with cosine $-3/5$, so $Ue$ is not parallel to $e$. Thus $f=0$. The entire table of spin product expectations must factor. This is a necessary condition even for one discrete step. It does not imply statistical independence of unobserved mechanism variables.

For the specified undiluted B target each conditional mean requires two directions. At least four pairs of reset directions are necessary and the independent construction attains four. The coupled construction has just three. For B at the principal common step, the [axis calculation](RATE.md) instead requires at least three directions per branch for $(0,1,8)$ or four for $(0,1,4)$. This gives lower bounds of six or eight direction pairs under the same assumptions. These counts apply to definite pairs in one preparation. They do not count bits of entropy or rule out other joint instruments.

## 2a · A measurement that distinguishes the preparations

Commit both choices before the first measurement. Obtain $d$ from minus the first sharp answer. Ask A at 1 on receipt two and B at 8 on receipt three. For a negative public opening mask apply the two words to the questions. This is one device with two inputs and independent service tickets. No distant entanglement test is involved.

Write $A_4,A_5,B_1,B_7$ for the sharp contrasts after the indicated changes. Both arms predict means $0,g$ after multiplying each sign by $d$. The product cancels $d$. Its mean is zero for independent choices. For coupled choices it is

$$
(1-g)(A_4-A_5)(B_1-B_7)/4.
$$

Without changes $B_1=B_7$. After both changes summing over the [actual switches](six.py) gives $(30+22\sqrt5)/625$, about $0.12671$. The two marginal predictions remain unchanged for all twelve questions. The product is sensitive to the coupling even when both separate readings agree.

| Preparation | Changes | Comparisons | Mean A | Mean B | Mean product |
| --- | --- | ---: | ---: | ---: | ---: |
| Independent | None | 7,786 | −.00283 | .44773 | .00950 |
| Independent | Both | 7,574 | .00026 | .44415 | .00528 |
| Coupled | None | 7,710 | .00233 | .44099 | .00726 |
| Coupled | Both | 7,650 | .02275 | .44157 | .13830 |

The simultaneous 95 percent radii for the twelve sign means are $\sqrt{2\log(480)/N}$, at most .04038. Condition on the opening masks. Each home's remaining decisions use independent ideal tickets across homes and releases. Within the same home the three scores can be dependent. The seeds give deterministic replays. All twelve forecasts pass. The plain product intervals contain zero. The turned product intervals are disjoint. The change in the coupled product violates stationarity on the specified joint algebra.

## 2b · Shared readings and limits

The [reader](pair.py) uses the opening peer's direct copies from the same home for all three later signs. Observers 0 and 79 agree on all openings. The independent audit reconstructs the tested axes, directions, signs and deliveries through settlement. Each preparation uses 192 complete releases at 80 homes. The first release agrees under all three orders. The receipts give the first seed, the SHA-256 of concatenated book digests, then negative and positive counts for A, B and their product, plain before turned. The [plan](PAIR_PLAN.md) specifies the schedule.

A stationary product reference now has an implementation using existing private comparisons. This construction selects the reset map and supplies the changes of question. It still has unequal principal modular steps. A common time law, a measurement of elapsed time between shared events, and the dynamics of an observer's field remain open.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.pair
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_pair.py
~~~
