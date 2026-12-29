# Opposite entropy changes from one preparation

**Janus Scatter · 2a · Observer measurements.** On 20 homes, the same small bias in two signs sent by home 4 raises one group's entropy and lowers the other's. One local comparison in each group predicts the entire first derivative. The joint sign record has zero derivative. An entropy change alone therefore gives no observer-independent sign for a source. The final law remains open.

[Plan](RESPONSE_PLAN.md) · [Reader](response.py) · [Counts and full-book digest](response.json) · [Checks](test_response.py)

## What changes

Use the positive comparison hand and [groups A and B](PANELS.md). Keep each member's three addressed signs on receipts 1 to 3. Use independent fair opening signs as reference. Allow an arbitrary distribution $P$ on the two signs $X,Z$ home 4 sends on contacts 0 and 2, to 2 and 3 respectively. Keep the remaining draws independent and unchanged. Write $x,y$ for the means of $X,Z$. The signs split verdicts into pulses. Changing them preserves the opening verdicts. Later replies can change.

Write $K$ for the negative log probability in bits of a group's fragment under the ordinary preparation. [Counting the compatible histories](INFORMATION.md) gives $K=60-B$, where $B$ counts hidden directions that reflect at receipt 2. At reference both groups have mean score 58.5.

## Why one pair suffices for the first derivative

If $u$ enters a home, the sign sent back on slot $k$ is
$$
v_k=u_{k-u_k}
=\tfrac12\left(u_{k-1}+u_{k+1}+u_k(u_{k-1}-u_{k+1})\right).
$$
A single input of mean $x$ among two independent fair inputs gives mean zero back along its own contact and $x/2$ along each other contact.

* Outside A the hidden edges are 3–4, 8–13 and 11–17. Of A's first triples only home 2 receives a changed sign. Its contacts are 0, 8 and 4. Home 0 is isolated outside A. The sign returning to 4 has mean zero. The sign to 8 enters the first place in the ordered pair from 2 and 9 that can hide the input from 13. Reflection requires $(-,+)$. Its probability is $1/4-x/8$.
* Outside B the edges are 1–6, 5–9 and 18–19. Of B's first triples only home 3 receives a changed sign. Its contacts are 4, 10 and 1. Home 4 is inside B and 10 is isolated outside. The sign to 1 enters the second place in the ordered pair from 0 and 3 that can hide the input from 6. Reflection has probability $1/4+y/8$.

All other reflection probabilities stay at $1/4$. The indicators depend only on the group members' outgoing signs at entry 1. Thus even for correlated $X,Z$
$$
\mathbb E_P K_A=58.5+x/8,\qquad
\mathbb E_P K_B=58.5-y/8 .
$$
Each entropy equals this expectation minus the relative entropy of the changed fragment distribution to its reference. The latter vanishes to first order at reference since the finite probabilities sum to one and the reference has full support on feasible records. For independent signs with $x=y=\epsilon$ the entropy derivatives there are $+1/8$ and $-1/8$ bits per unit mean. The local comparison gives a contribution to the whole score. The entropy of the binary reflection indicator itself has a different derivative.

## How much information is lost at finite bias?

B sees $Z$ at 3 and recovers $X$ by inverting the three outputs from 2 received at 0, 8 and 4. A sees $X$ at 2. Its ability to recover $Z$ involves two tests.

1. At 3, with contacts 4, 10 and 1, the inverse gives $Z=v_{v_0}$ with cyclic indices. A reads $v_1,v_2$. If equal they give $Z$ directly.
2. The remaining sign $v_0$ is free precisely when 4 reflects at receipt 2. This happens for signs $(-,+)$ from 2 and 12. Otherwise A can recover $v_0$ from the replies of 4 at 2 and 12.

At reference the output triple at 3 is uniform. Given either value of $Z$, half the triples have unequal $v_1,v_2$. When unequal, switching $v_0$ exchanges the two possible values of $Z$ with equal reference weights. The reflection test has probability $1/4$ at either value of $X$ because the sign sent back by 2 is fair. These tests use distinct homes' independent inputs conditional on $X,Z$. Hence A misses $Z$ with probability $1/8$ for **every** source pair. The [inverse](panels.py) pairs the two alternatives within each such fragment.

Let $D_X=1-H_P(X)$ and $D_{Z|X}=1-H_P(Z\mid X)$ in bits. B's likelihood ratio to reference is $4P(X,Z)$. A has that same ratio when it recovers both signs and $2P(X)$ on a miss. Taking the expected log ratios gives the exact entropies
$$
\begin{aligned}
H_A &= 58.5+x/8-D_X-\tfrac78D_{Z|X},\\
H_B &= 58.5-y/8-D_X-D_{Z|X},\\
H_{AB} &= 60-D_X-D_{Z|X}.
\end{aligned}
$$
For example if the signs are fair but always equal, neither mean score moves. A loses seven eighths of a bit and B loses one bit. This is a deduction for a changed preparation. The releases below used only the ordinary preparation.

## Test on settled books

On 8,192 ordinary bookings, the derivative of the opening log likelihood in natural units at zero common bias is $X+Z$. Each group first reads its list size and local reflection indicator $I$ without a separate source report. Pool with home 4's checked opening signs to average $(X+Z)(1.5-B)$ and $(X+Z)(1/4-I)$. These estimate the derivatives by differentiating the finite preparation probabilities.

| Group | Whole fragment | Single pair | Predicted |
| --- | ---: | ---: | ---: |
| A | 0.13196 ± 0.07881 | 0.13019 ± 0.03132 | 0.125 |
| B | −0.10413 ± 0.07881 | −0.12177 ± 0.03132 | −0.125 |

The [planned bounds](RESPONSE_PLAN.md) cover the four comparisons jointly with at least 95 percent probability under independent ideal bookings. Both groups use the same releases. This comparison tests a change of probability weights on the ordinary record ensemble. It supplies neither a temperature nor a calibration as work, stress, proper area or gravitational attraction. These groups were chosen by contacts and have no surveyed volume.

## Replay

Set `KERNEL` as in the [replay guide](README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter
python -m "$m.response" "$KERNEL"
python -m "$m.response" --report
~~~

Each complete Collider book was compared to Python settlement. The [archive](response.json) lists $X,Z,B_A,I_A,B_B,I_B$ followed by multiplicity. The report uses that archive. The shared digest covers all complete releases in order.
