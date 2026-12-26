# Can six calibrations replace the signed registers?

Yes, on the two grouped questions tested here. A second implementation uses only tables of future replies. It reproduces both original book digests. The key constraint is what a peer can predict **after a grouped answer has been ignored**. This assumption can fail even in a service with identical frequencies for the first answer.

[Plan](SIX_PLAN.md) · [Service](six.py) · [Exact tests and replay](test_six.py) · [Original experiment](GROUP.md)

This is the experimental Janus Balance service. Janus is the reference candidate and the final law is open.

## 1 · Substrate

Give the home one probability for each fine option $T$ in the fifteen question frames. Denote the table by $z$. Each frame sums to one. The second implementation never carries a vector of signed amplitudes or changes the signs of paths. It uses exact elimination on the calibrated tables. A coefficient in this calculation can have either sign. Every actual branch must have nonnegative probabilities, and all fifteen frames must give its same total weight.

The three opening signs, peer contacts, question timing, public pulses, later sharp service and stopping rule are unchanged. The two switches use different memories. We compare only what observers can receive.

## 2a · Observer measurements and effective fields

For a fine comparison let $c(u,v)$ be the negative mean product of the two sharp answers with requests $u,v$. For a retained turn $R$ this is $u\cdot Rv$. Since the six native axes have outer products summing to $2I$, the [earlier calibration](RELATION.md) gives

$$
z_T=\frac14+\frac18\sum_v c(Tv,v)
$$

using one orientation per axis. The tests compare the six sharp switches with every entry of the sixty original tables. For a changed detector use the same calibration on the changed sharp replies. This linear extension is a premise. The program computes these probabilities from [actual switch allocations](menu.py), without a fit to the grouped results.

### Forget one answer

In each frame take the native half turn $K$ that exchanges the two indices within each pair by right multiplication. For a frame with first member $V$, turn the left port names by $VKV^{-1}$ and the right ones by $K$. This permutes the sixty questions by an involution $S$. The four fine options in the chosen frame stay fixed. Require that **asking for the pair and ignoring the answer** give the same future fine table as doing nothing or applying this permutation, with equal chances. Thus the unread table must be

$$
Ez=(z+Sz)/2.
$$

We also require that on mixtures the fine table determine the probabilities of a group and every subsequent fine answer. This makes the unnormalized branches $L_0,L_1$ linear on the span of the tables. Indeed a linear dependence can be separated into two positive sums of equal total mass by summing a frame. After division these are indistinguishable mixtures. Applying the same branch to them gives the same joint probabilities.

Require repetition with unchanged future statistics, $L_iL_j=\delta_{ij}L_j$. Summing gives $L_iE=L_i$. Thus knowing the branch on the unread subspace suffices. This argument uses the subsequent statistics on repeat. Repeating the bit alone would be insufficient.

### How many tables suffice?

The sixty original response tables span ten dimensions. Exact elimination gives rank six after averaging the port names in either frame. The four named certain inputs yield only four dimensions. Two more are available from the [single detector changes](DERIVATION.md).

| Frame | Pair | Ordinary certain indices | Start | Changes on the second request | Weights on the displayed indices |
| --- | --- | --- | ---: | --- | --- |
| 0 | Inside | 0, 1 | 0 | 8 then 9 | 1/5, 4/5 |
| 0 | Outside | 2, 3 | 3 | 8 then 9 | 4/5, 1/5 |
| 3 | Inside | 0, 2 | 0 | 4 then 5 | 1/5, 4/5 |
| 3 | Outside | 1, 3 | 3 | 4 then 5 | 4/5, 1/5 |

The service chooses the first two-axis word with both probabilities positive in one pair and zero elsewhere. These changed tables lie in the ten-dimensional span. Each is fixed by $E$ and differs from a mixture of the fine labels with those weights. Together the six tables $z_j$ form a basis for the unread subspace. At least six independent columns are needed to span that space.

A certain input in this basis must be preserved. Indeed the impossible branch has zero total and nonnegative entries, so the possible branch must return $Ez_j=z_j$. Thus if $Ez=\sum_j b_jz_j$, the unique answer is

$$
L_i z=\sum_{j\text{ certain of }i} b_j z_j .
$$

This also shows why the fourth requirement in the [plan](SIX_PLAN.md) needs no separate assumption on these six inputs. The program divides by the positive branch weight only after a choice. Exact checks cover both orderings of the answers, idempotence, the unread table and all branch weights on the sixty initial tables.

The control that privately chooses a fine label passes the four original certainty checks. On the changed input it gives the mixture in the last column and loses part of the future response. Hence it fails the unread comparison. The conclusion depends on the specified equivalence of mixtures, the changed calibration, the fair relabelling and repeatability. Establishing these conditions from a simpler autonomous service remains open.

## 2b · Shared predictions

An [independent path sum](group_paths.py) and the two branch maps give the same probability for every continuation of all four openings, including zero probabilities. The program settles the 120 original releases at each size and repeats the first booking under three orders. Observers 0 and 19 or 0 and 79 agree on all origins. All later replies reach their direct peers. The concatenated book digests equal those of the two signed runs in the [original receipts](group.json).

This is a replay of the same 240 releases with no new statistical power. The equivalence concerns the offered finite protocol. It leaves other joint questions and local clocks open. There is no evidence here of a propagated particle.

## Replay

~~~sh
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_six.py
~~~
