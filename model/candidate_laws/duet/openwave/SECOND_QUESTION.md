# Can a change of phase at 0 change a later tick at 6?

**Yes, even at fixed loads, prices and opening scores.** After
release observer 6 counts every question, including waits. The
probability that its second answer is ready changes by about
$1.54\times10^{-7}$ when only a relative phase at 0 is reversed.
The effect requires a shared contact that both can accept.

[Calculation](second_question.py) · [Receipt](second_question.json)
· [Duet](../SPEC.md). To repeat from the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.second_question
~~~

## 2a · What the receiver records

On the 20-home sphere set every reserve to 3 and every edge to
zero. Home 0 starts in $(e_1\pm i e_2)/\sqrt2$. Both components
have score one. The receiving home starts in $e_0$ and all others
in $e_4$. Use the ordinary lottery with no chosen offers, required
outcomes or exclusions. Only the receiver's second readiness bit
is scored. The receiver's first ready probability is $e^{-3/16}$
on both preparations.

First use single loads everywhere, moving the receiving preparation
between independent experiments. Then place three doubles at 0, 6 and
a third home, leaving all others single. Repeat with three vacancies
instead. In the last two groups the receiver stays at 6.

| Preparation | Receiver | Third sign | Ready given +i opening | Ready given −i opening |
|---|---:|---:|---:|---:|
| Singles | 6 or 4 | — | .829864065392 | .829863911806 |
| Singles | 1 or 13 | — | .829906274927 | .829906274927 |
| Three like signs | 6 | 4 | .829425487028 | .829425333433 |
| Three like signs | 6 | 1 or 13 | .829425513265 | .829425513265 |

These are calculated ensemble probabilities. The contrast is much
smaller than the sampling error of a small set of trials. For
example, even one million independent openings per arm would give
a standard error of about .00053 on the difference. No detector
precision or clock conversion to seconds is assumed.

## 1 · Why the effect is possible

Every payment is at its floor. Equal loads give quiet comparisons.
A single and a deviation cannot afford their moving alternative.
No opposite pair exists. Face and reserve comparisons cannot write
anything here. Thus every sign persists at its starting home.
All hands outside the source and receiver stay in the upper sector.
Within this sector the ready probability $d$ is the same on every
direction and after every answer.

Let $p_0,p_1$ denote the ready probabilities at scores zero and one.
A quiet turn can move amplitude between these scores. A change of
phase *between* triplet and doublet would instead be invisible to
all these clocks by the [coarse observation proof](BACKREACTION.md).
The present inputs vary phase *within* the triplet. The difference
between the two preparations is first seen in a probability when
a turn mixes the two components into the ground direction.

### Sum all earlier questions

Let $r$ be the receiver. Ignore offers touching neither 0 nor $r$.
They preserve the prices and the upper readiness of every possible
partner. Among the remaining offers let $m$ be the probability that
only 0 is touched. For adjacent receivers $m=17/50$, from the
[offer weights](release.py) of the union. At 13 it is $1/2$.

Use the ready and waiting filters $R,W$ of 0 and write
$\mathcal L_A(X)=AXA^\dagger$. Before the first question of $r$,
the operation for one more question of 0, including its probability,
is

$$
K=m(\mathcal L_R+\mathcal L_W)
+\sum_j w_j d(\mathcal L_{U_jR}-\mathcal L_R).
$$

The sum uses only quiet load settings at 0 avoiding $r$.
Each oriented setting has weight $w_j$ conditional on touching the
union. The correction replaces the ready branch by the actual turn
only if the partner is ready too. All waiting, blocked and other
answers are retained in the first term. The average source input at
the first receiver question is therefore

$$
\bar\rho=(1-m)(I-K)^{-1}\rho_0.
$$

The series converges since $K$ multiplies the trace of a positive
input by $m$. The calculation also stops after 60 such offers and
puts the unresolved probability on the opening. This can change any
probability by at most $m^{60}\le 2^{-60}$. The two methods agree
within $10^{-13}$. For single loads with receiver 6, the inferred
probabilities that 0 is ready on a joint question are .88243847044
and .88209654059.

### The receiver's two questions

On its first question $r$ is still in $e_0$. Only a quiet load
comparison with both homes ready can rotate it. Write $v_j$ for
the weight of each such oriented offer among all questions of $r$,
$\tau_j=1-|(U_j)_{00}|^2$ and $b_j$ for the partner's probability
of being ready. This is $d$ except at 0, where it is
$\operatorname{Tr}(R^\dagger R\bar\rho)$. No intervening action
can change the receiver before its second question. Hence

$$
P_r(\text{ready on question 2}) =
p_0+p_0(p_1-p_0)\sum_j v_j b_j \tau_j.
$$

An independent check of this last step uses the executable on a
mixture representing the averaged input. It sums every load choice
and all four pairs of ready and waiting answers, retaining the
unchanged probability on face and reserve offers. Agreement is
within $10^{-12}$.

The axial 0–1 turn preserves the ground direction, so $\tau_j=0$
there. Home 13 has no direct comparison with 0. With three like
signs at 0, 6 and 4, the 0–4 turn can change the readiness of 0
before 6 is asked anything. Moving the third sign to 1 leaves only
an axial prior turn. Moving it to 13 leaves no prior turn. The two
zero contrasts follow without resolving a small numerical residual.

## 2b · Which histories differ?

The phase can first affect 6 through a prior turn at 0 followed by
a shared 0–6 offer as the first question of 6. Only the second
answer at 6 is scored, even if that causal sequence never occurs.
No alignment of the clocks at 0 and 6 is required.

This gives a control for interpreting clocks in OW-03 and OW-27.
A shared readiness condition suffices for the entire difference.
A persistent sign can be present, but singles also give the effect.
The reading supplies neither a rigid rest frequency nor a calibrated
gravitational time delay.
