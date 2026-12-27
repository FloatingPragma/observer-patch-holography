# Can one comparison advance both hands?

**Yes, on a specified instrument.** Starting with two different stationary readings, one law of composition fixes the ratio of their angular rates. Calibrating on A and ordinary signs predicts a withheld B score between 0.3139 and 0.5061. The score was **0.4281** from 1,280 comparisons. A rival that makes the rate proportional to the bias predicted at least 0.8520.

[Plan](ODDS_PLAN.md) · [Instrument](odds.py) · [Calibration](odds_pilot.json) · [Prediction before the held releases](ODDS_FORECAST.md) · [Held readings](odds_held.json) · [Audit](odds_replay.py) · [Tests](test_odds.py)

This is the experimental Janus Balance service. Janus is the reference candidate and the final law is unknown. OPH-04 and OPH-09 remain partial. The [previous test](ROUTING.md) kept fixed changes of question and tried to find a reference that would give both of them the same modular step. Here we retain the [independent preparation](PAIR.md) and change the rule for moving the questions. This is a new apparatus. It uses no second rate calibration.

## 2a · What an agreement requirement buys

For a binary reading with mean $r$ in $(-1,1)$ the ratio of positive to negative probability is $o=(1+r)/(1-r)$. For two independent such readings, in the group where the signs agree, the ratio for their common sign is $o_1o_2$. Disagreements remain in the books.

Require the following of the instrument. The unwrapped turn for a reference depends only on its maximal sign odds. The larger the odds, the larger the turn. Accumulate the same turn whether independent odds are composed by agreement or applied successively, with a common axis and sense. Require this also for arbitrary finite repeated groups, including comparison between groups of different sizes. These are design requirements. The output signs of consecutive interrogations need not be independent.

Write $F(o)$ for that turn. For any two accessible odds $u,v>1$, additivity gives $F(u^k)=kF(u)$. Consequently $u^k<v^j$ exactly when $kF(u)<jF(v)$. The positive rational cuts for $\log(u)/\log(v)$ and $F(u)/F(v)$ coincide. Thus the rule fixes $F(o)=c\log o$ on these references for one positive constant $c$. No continuum of input settings is needed for this implication. A finite record alone cannot prove the unbounded composition requirement. It can reject a rival at a specified resolution.

The [six comparisons](DERIVATION.md) determine the contrast of every sharp question on a prepared direction mixture of mean $m$. Its maximum over the sharp directions in the closure is $r=|m|$. This maximum is inferred from the response table. The experiment does not observe an infinite family of agreement groups. Choose the axis along $m$ and the sense from the orientation of ports 0, 1, 4. A rotation about this axis leaves the preparation stationary. The rate law gives the angle

$$
cL,\qquad L=\log\frac{1+r}{1-r}.
$$

Within the two-level description the reference $\rho=(I+m\cdot\sigma)/2$ is faithful. Its two eigenvalues have ratio $\exp L$. Conjugating a question by $\rho^{-it}$ rotates its vector by $tL$ about this axis, since the off-diagonal matrix element in the eigenbasis acquires the relative phase. On the product of the two independent references the imaginary powers factor. Thus on this algebra the two movements implement one modular step of size $c$. The argument uses the pre-interrogation reference, conditional on the earlier public records. The outcomes update the directions. They do not leave every later preparation in the same reference.

The service chooses $c=1$. The independent comparison below infers the first angle with a principal branch assumption. Neither the [continuous extension](../../../Lean/Dynamics/StoneConverse.lean#L749) nor the [example of a hand](../../../paper/executable_observer_construction.tex#L594-L613) forces this instrument or its trigger. The reversible group acts on questions. Actual resets, records and the finite experiment need no reversible evolution of the whole repair.

## 1 · What the executable rule does

Take the ordinary joint opening with the independent routing. Let $g=1/\sqrt5$ and $s=(1+g)/2$. The opening's masked sign selects whether to use port 7 or its opposite 4 for the second branch of B. The [opening symmetry](PAIR.md) makes that sign independent of both reset choices. As before let $d$ be minus the first ordinary answer. After removing $d$ the two means are

$$
m_A=(u_4+u_5)/2,\qquad m_B=s u_1+(1-s)u_j,\qquad j=7\ \text{or}\ 4.
$$

Before either interrogation the earlier labels leave both distributions intact. The implementation sums over the detector's actual single-axis and pair choices. It uses their six contrasts to compute each norm, since the sum of the six squared projections is twice the squared norm. The preparations give $r_A^2=s$ and $r_B^2=(15\pm2\sqrt5)/25$, with plus for 7. The log gaps have irrational ratio for either choice. The field norms of the two squared biases and their quotient are $1/5,41/125,25/41$. The independent sign changes in the [gap proof](RATE.md) therefore apply in both cases. This establishes a frequency relation in the specified construction. It supplies no measurement of a phase deficit for an unknown waiting time.

At receipts 2 and 3 the home asks on 4 and 1, respectively. It keeps two separate signed ports. At 4 and 5 it asks on 0 and 5 and uses the resulting answers for the first reset comparison. On 80 homes there is room for three more pairs of questions. A supplied matching pairs direct neighbours. At each new pair both homes compare the two public masks from the preceding B replies. Both move their settings on disagreement. Agreement leaves them alone. After settlement the partners can reconstruct the advance history from either end. Neither scheduler order nor the number of messages still in transit controls the angle.

The hand keeps the signed count of advances and a reference code. For each of the six switch axes let $x_i$ be the contrast of the rotated sharp question on that direction. As in the [switch proof](DERIVATION.md) distribute mass $|x_i|/(1+\sqrt5)$ to that axis and split the remainder equally. On mass $p_i$ the two probabilities of selecting the positive outlet for the two private sides are

$$
\frac12\left(1\pm\frac{x_i}{p_i(1+\sqrt5)}\right).
$$

The service assigns both alternatives before reading the private side. Every request, comparison, reply and forwarded copy runs through the original contacts. The new questions use ball arithmetic to enclose the ticket thresholds, taking more ticket digits whenever the interval could meet a boundary. The decision is exact whenever the intervals separate. With ideal independent uniform bits this occurs almost surely for the positive masses used here. The finite counts need no table of future decisions. Higher precision and an unbounded count would have an additional cost. The [independent replay](odds_replay.py) builds a Cartesian basis from the signs, rederives the two mixtures directly and checks every decision against separate 256-bit enclosures. It rejects an ambiguous first ticket word. All tested decisions resolved. The two paths share the native port order, arithmetic library and preparations.

## 2b · A transfer that can fail

On 80 homes observers 0 and 8 are one such pair. The reader uses all 40 disjoint pairs, with the same rule for each. The two partners need only their own outgoing masks and the copies they received from each other. In particular a home can read its partner's signed products even though it cannot see either private reset. Observers 0 and 79 agree on all openings. On 20 homes the first and last observers are 0 and 19. There are ten pairs including 0 and 1, but settlement leaves no room for an advance.

Write $w_i$ for the answer at receipt $i$. For a sharp reset on signed port $w_i u_q$, multiplying the next answer of that hand by $w_i$ cancels the last sign in the conditional expectation. Thus $-w_2w_4$ and $w_3w_5$ have the same mean $g$. They compare two ordinary questions, without a moving hand. At fixed cumulative count $n$, if $\alpha$ is the first angle then the predicted products for the final pair are

$$
\begin{aligned}
\mathbb E[w_8w_{10}]&=\cos(n\alpha),\\
\mathbb E[w_9w_{11}]&=z+(1-z)\cos(n\alpha L_B/L_A).
\end{aligned}
$$

The first probe is perpendicular to its axis. In the second, $z=(u_5\cdot m_B)^2/r_B^2$ is the squared projection along the axis. The dot product is $g(2s-1)$ for 7 and $g$ for 4. Each setting is an absolute turn from the original question. When the setting holds still **after** it has moved, a fresh reply can differ from the last one.

The [192 calibration releases](odds_pilot.json) estimate $g$ and the principal first angle, using only the two ordinary contrasts and $w_4w_6$ after a first advance. The [prediction](odds_prediction.py) propagates the full calibration rectangle with interval arithmetic. It uses the geometry and weight relation $s=(1+g)/2$ of the specified law. It assumes no second reading to select the scale. The linear rival uses $r_B/r_A$ instead of $L_B/L_A$. The comparison keeps both rules on the principal branch.

The [held releases](odds_held.json) check the reference on 80 complete books of 20 homes and 256 books of 80 homes. The first columns use the two ordinary contrasts and the initial sign means after removing $d$.

| Homes | Contrast | A at 4 | B at 1 with 7 | B at 1 with 4 |
| ---: | ---: | ---: | ---: | ---: |
| 20 | .43688 | .72125 | .84383 | .61787 |
| 80 | .44473 | .71230 | .85296 | .58453 |
| Law | .44721 | .72361 | .84721 | .60000 |

On the 80-home chart the final signs at the **same pair of receipts** separate the four advance counts.

| Reading | Zero | One | Two | Three |
| --- | ---: | ---: | ---: | ---: |
| A | 1 | −.80776 | .31133 | .30240 |
| B with 7 | 1 | −.82213 | .76815 | −.35410 |
| B with 4 | 1 | .50000 | −.02956 | .42813 |

Use simultaneous 95 percent radii $\sqrt{2\log(880)/N}$ for the 22 specified means under the ideal independent ticket model. Condition on the masked signs that determine the grouping. Each uses an independent fair orientation, so these masks reveal no information about the underlying response. Within a group the reset products have fixed conditional probabilities given the previous signs. The calibration contrasts on the two hands use separate tickets. The three scores at a home need no independence from one another for the joint bound. The seeds define deterministic replays.

All held intervals contain the exact predictions. Every final interval meets the [calibrated range](ODDS_FORECAST.md). On the reserved B comparison with 4, there are 914 positive and 366 negative products after three advances. The observed interval $[.3251,.5311]$ is disjoint from the linear prediction $[.8520,.9631]$. At zero advances all 2,624 A products are positive. At one advance 7,034 of 7,782 are negative. A rule advancing with every completed pair independently of the masks cannot explain that split.

**What remains tied.** The law now gives the prepared pair one modular interval per disagreement. Both hands respond to the same event on the same book. An external controller reproducing the event rule gives the same readings. Neither the agreement requirement nor the trigger follows from the reference Janus law. No reading changes if the same deliveries are spaced further apart. The cosine comparison alone cannot establish orientation, resolve arbitrary windings or identify a proper duration. In particular the stationary reference of the local device has not been identified with the reference of a field in a ball. No gravitational clock shift or rest mass follows.

The [next comparison](QUADRATURE.md) changes the last questions to detect a reversal and bound time aliases over a specified range.

## Replay

The [plan](ODDS_PLAN.md) specifies schedules and seed blocks. The receipts include the native atlas hash, preparation size and SHA-256 of concatenated book digests in seed order. The sign counts are negative then positive. The first seed of each block gives identical books under all three orders. The remaining seeds cycle through those orders. The audit checks every delivery through the terminal entry.

~~~sh
python -B -m model.candidate_laws.janus_balance.odds_trial
python -B -m model.candidate_laws.janus_balance.odds_trial --held
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_odds.py
~~~
