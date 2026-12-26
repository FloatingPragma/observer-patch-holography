# Can another measured answer change a reply to the same question?

**An opening product predicts a different reply even with the preparation and requested port held fixed.** The source score is .516 with a conditional half-turn and .019 in the control. The same records admit a detector that turns its own measurement axis.

[Plan](DRIVE_PLAN.md) · [Service](routed.py) · [Reader](drive_trial.py) · [Counts](driven.json) · [Tests](test_driven.py)

Experimental variant of alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This is a finite comparison for OPH-03, OPH-04 and OPH-11. The [first test](PAIRED.md) changed which questions were asked. Here the preparation, type and port of the scored question are independent of a particular earlier answer even though its response can depend on that answer.

## 1 · What is left free?

There is an obstruction to just correlating the weak products. Suppose the unnormalized response after one weak sign is the [calibrated branch](PROOF.md) $F_i$, including its probability. Assume mixtures give linear maps on the weight and three contrasts, including when a second report is specified. Assume the joint refinement has positive responses in the same round cone. Keep the second preparation fixed.

For a specified second report let $G_i$ be its subbranch. On a signed native input $(1,u)$, the response $F_i(1,u)$ lies on an extreme ray. Both $G_i$ and $F_i-G_i$ are positive. Therefore $F_i^{-1}G_i$ acts on each such input by a scalar $c_u$. The inverse exists since the weak filter is invertible. Applying this map to $(1,0)$ by averaging opposite inputs gives

$$
\left((c_u+c_{-u})/2,(c_u-c_{-u})u/2\right).
$$

The result must be independent of the axis. Two nonparallel axes force the vector to vanish. All the scalars coincide for this sign. If the second report also has a marginal independent of the first preparation, the two sign coefficients coincide since the weak sign probabilities vary. Under these assumptions the second report is independent of the weak product. This argument uses the twelve native inputs and the **assumed** cone for refined responses. It imposes no such conclusion on two later reports with an intervening exchange.

The new design changes an intervening comparison. Preserve the weak mean on every input, allow the two values of a shared sign to act by proper rotations and require their products to compose. The positive sign acts by identity. The only nonidentity choice for minus is the half-turn about $M$. A proper rotation fixing $M$ rotates its orthogonal plane, and twice its angle must vanish modulo a full turn. Hence

$$
R v=2M (M\cdot v)/d-v,\qquad d=M\cdot M.
$$

This selects the comparison **within the design**. The choice to apply it before a terminal sharp answer is supplied. No turn is accumulated in the travelling header. On the input $u_1$, $R u_1$ is outside the twelve signed directions. Merely renaming native ports cannot implement the whole operation.

## 1 · Give the comparisons a measured source

Write $x,y$ for the two reported signs, $w=xy$ for their measured product. As in the [paired experiment](PAIRED.md), let $b_{hj}$ be the product of the other two first signs at home $h$. Define $c_{hj}$ the same way using the other two products $w$. Thus $b_{hj} c_{hj}$ is the comparison of the other two second signs. In both arms use those second signs for the incoming comparison,

$$
a_h^t=\prod_{j\sim h} b_{jh}^t c_{jh}^t,\qquad
b_{hj}^{t+1}=b_{hj}^{t-1}a_h^t b_{jh}^t c_{jh}^t .
$$

Read $z_{hj}=b_{hj}b_{jh}$ on each shared contact. On receiving a report from $h$, if the next request at $j$ is sharp, the turn arm applies $R$ before answering exactly when this contact had negative $z$. The control uses the same pulse rule without that response. Both keep the ordinary sharp reset to the newly reported signed direction. All these inputs come from earlier local and delivered words. The existing coverage proof still gives identical settled books for every order. The service uses no new header or fitted weight.

For a closed loop multiply $z$ along its links to get $W$. Every vertex contribution $a$ cancels twice. Each loop vertex contributes each of the two products along the loop once and the third one twice. Thus

$$
W^{t+1}=W^{t-1}W^t
\prod_{h\text{ on loop}} w_{h,\mathrm{previous}}^t w_{h,\mathrm{next}}^t .
$$

The [reader](drive_trial.py) checks this simultaneously for all cycles by checking that the remaining edge ratio is a vertex gradient. Without the product factor the rule would instead force a three-report repeat. The comparison dynamics can now depend on measured answers. The equation is a binary identity with a measured source. It supplies neither a stress measurement nor a metric.

### Cost

The [sign compiler](../SIGN_CHANNEL.md) uses private native comparisons and rational randomization. The exact test covers every starting direction, orientation and signed excess from −11 to 11, including combinations beyond those needed for the two finite runs. The 726 distinct probabilities for the turned sharp question each need at most 19 elementary signs in this class. For starting port 5, forward orientation, excess −2 and question 7, even 18 signs fail the envelope bound. The previous sharp budget of 13 does not cover this table. The other questions retain their old budgets.

## 2a · Hold one input out

On 20 homes choose $H=0,19$, separated by five contacts. At each use all three transfers from $H$ to a neighbour $J$ on emission 1. Follow the route into the next reply from $J$ to $A$ on emission 2. Here $A$ is the next neighbour after $H$ in the order at $J$. Select the native neighbour $B$ following $J$ at $A$. Reserve $U$, the opening product from $A$ to $B$.

Require the request from $H$ to be weak and the one from $J$ sharp. The latter is decided by the first sign sent from $H$. This choice is independent of $U$. The input to $H$ comes from a different opening, and $A$ is two contacts from $H$. The detector port is drawn independently at $J$. Its response has yet to be read.

The sign $z_{HJ}^1$ is a product of eight opening second signs. Four come from the other two neighbours of $H$, four from the other two neighbours of $J$. One of these is $y_{AB}=x_{AB}U$. Replace this factor by $x_{AB}$ to find $b$ with $z_{HJ}^1=b U$. The [geometry check](drive_trial.py) verifies the eight distinct factors and the absence of the five other reserved products. The six sources affect neither the selected settings nor any other selected probe's preceding products.

Use the two weak products to reconstruct the input $v$ for the sharp request on port $q$. The ordinary prediction is $u_q\cdot v$ and the turned prediction is $u_q\cdot Rv$. Assign these to $m_+$ and $m_-$ for source values $+1,-1$ according to $b$. Select the first 512 eligible probes with $|\Delta|=|m_+-m_-|\ge .9$. This restriction uses the prospective contrast alone, with both $U$ and the final answer $w$ withheld.

## 2b · Predictions

The opening sign has mean $g=1/\sqrt5$ and is independent of its first pulse. Given the earlier probe data, selection and fresh settings, the six reserved products still have independent opening distributions under the indexed ticket assumption. The six final answers use independent tickets. For

$$
Z=(U-g)w\,\operatorname{sign}(\Delta)/(1-g^2)
$$

the turn arm gives conditional expectation $|\Delta|/2$. This follows by averaging over the two source values with weights $(1\pm g)/2$. The settings control gives zero even with an arbitrary response independent of the reserved product given the predictive data. Separately test the mean residual of $w$ against the forecast for the realized $U$. All readings are checked against the direct recipient's copy.

The conditional range of $Z$ is at most $2/(1-g)$. For the residual condition also on the sources, giving range two. The four Hoeffding radii follow by conditioning on the selection data across all bookings and using a union bound. Too few eligible probes would fail the plan.

| Service | Reading | Predicted | Measured | Simultaneous 95 percent interval, rounded out |
| --- | --- | ---: | ---: | ---: |
| Turn | Source score | .57844 | .51597 | [.26125, .77068] |
| Control | Source score | 0 | .01874 | [−.23597, .27346] |
| Turn | Residual | 0 | .02013 | [−.12068, .16093] |
| Control | Residual | 0 | .03494 | [−.10586, .17575] |

The turn interval excludes zero. The two score intervals overlap by about .012. The planned thresholds pass. The [receipt](driven.json) gives the seed range, native chart and book digests. Rows are signed excess, question port, base sign $b$, source, final answer and count. The 4,096 full 20-home releases supply both scores. The 64 additional 80-home releases test the transitions and loop identities only. Every first booking agrees across the three orders.

### How much information must cross?

There is a consequence of the registered score that uses no assumption about a detector angle. Fix the data used to choose the probes and the two prospective readings, keeping $U$ and $w$ hidden. Let $p=(1+g)/2$. Write $r_+,r_-$ for the two actual conditional chances of a positive answer given the source. Then $E[Z]$ under this conditioning is $\operatorname{sign}(\Delta)(r_+-r_-)$. This follows from the known source probabilities even if the predicted response table is wrong.

The information in the binary answer about the source, in nats, is

$$
I=H(p r_++(1-p)r_-)-pH(r_+)-(1-p)H(r_-)
\ \ge\ 2p(1-p)(r_+-r_-)^2,
$$

since the binary entropy has second derivative $-1/[x(1-x)]\le-4$ and is continuous at the endpoints. Averaging over the selected trials and using convexity gives $\bar I\ge(2/5)\overline{E[Z]}^2$. The positive simultaneous lower endpoint above therefore gives **at least .0273 nats per selected probe** in the turn arm. This is a lower bound for the average over these settings, using the same conditional independence assumption as the score. It uses no histogram fit and spends no additional error probability.

If a proposed reader uses a message and local randomness independent of the source given that message and the predictive data, the message must convey at least this much information on average. Indeed conditioning on the message as well as the answer cannot increase the remaining source entropy. The actual comparison $bU$ conveys the whole source bit given $b$. This is an information requirement on the reader. It does not measure work, heat or the modular energy of a region.

### What the result leaves tied

A [same-home comparison](SAME.md) tests whether the detector can instead use one common response across all contacts.

A change of the requested native port cannot explain the entire turned table. But the law can equivalently be implemented by a detector with access to the shared comparison, measuring the question along $R u_q$ instead of rotating the input. Indeed $u_q\cdot Rv=(R u_q)\cdot v$. The sharp reset uses exactly the same reported port and answer in either implementation. All later report probabilities therefore also agree, by induction.

This excludes the control that only changes which questions get asked on these histories. It leaves a conditional detector tied with the input turn. A stronger test would put the responding instrument outside access to the conditioning record, state what actually crosses that cut and require a further answer with independent calibration. No proper duration, interacting continuum, metric or particle identification follows here.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.drive_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_driven.py
~~~
