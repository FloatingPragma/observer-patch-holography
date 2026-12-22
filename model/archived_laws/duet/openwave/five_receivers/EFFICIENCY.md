# Recover three rates when the detector misses answers

**One more recorded tag removes a detector ambiguity.** A receiver
can miss different fractions of ready and wait reports and still
infer all three tick probabilities on a single family of matched
trips. The critical assumption is that the relative efficiency
between the two replies also applies to that extra tag.

[Calculation](efficiency.py) · [Results](efficiency.json) ·
[Three panels and their clocks](CLOCK.md).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.five_receivers.efficiency
~~~

## 1 and 2a · A changed readout on the same journeys

Keep all 36 signed histories, inputs, detector settings and the
original comparison rule. The extra load question at the arrival
home still has the external partner waiting. Apply a separate
positive retention probability to each analysis row in each of
the baseline, ready and wait panels. Within a row and panel use
the same retention for every launch and terminal tag. Missing
reports contribute zero. Keep the denominator of all openings.
These are calculated losses applied to the native joint probabilities.

### Two rates survive unequal efficiencies

Let $A,B$ be the ready and wait matrices divided on the right by
the baseline matrix, as in the [clock comparison](CLOCK.md). With
the new detector, $A=H_R L F_R L^{-1}$ and $B=H_W L F_W L^{-1}$
for two unknown positive diagonal gains. The two ideal filters
still obey $F_R=tF_W+cI$. Write $g_i=(H_R)_{ii}/(H_W)_{ii}$.

For each row with a nonzero off-diagonal response in $B$ the
off-diagonal ratio gives $t_i=g_i t$. Subtract $t_i$ times row $i$
of $B$ from row $i$ of $A$. Only the diagonal entry $G_i$ survives.
Divide row $i$ of $A$ by $G_i$. The resulting matrix $U$ is
similar to $F_R/c$, and $U-I$ to $tF_W/c$.

One setting gives no such ratio. At arrival home 2 the immediate
analysis across 2–9 selects a pure lower score in the phase contrast.
Both quotients have zero off-diagonal entries on that row. Put the
row first. The matrices are block lower triangular. Omitting that
row and column **after** baseline division removes exactly one root.
The two groups are still distinguishable by multiplicity. The other
arrival homes use all six rows.

Let $y_0,y_1$ be the smaller and larger multiplicity roots of $U$.
The [two-rate inversion](CLOCK.md) uses $z=y_1/y_0$ and
$w=(y_1-1)/(y_0-1)$. It recovers $p_0,p_1$ and $-\arg z$ without
the efficiencies. Even the upper phase survives because $g_i$ is
positive. On a mixed row define $C_i=t_i y_0/(y_0-1)$. Its argument
is the upper phase relative to ground. Its magnitude gives only

$$
u_i=|C_i|^2\frac{1-p_0}{p_0}
   =g_i^2\frac{p_D}{1-p_D}.
$$

### Why the extra tag matters

The ambiguity is exact for the complex contrasts alone. At just the
inserted question halve the upper ready probability while keeping
the phase. This multiplies the ready contrast by $1/\sqrt2$ and the
wait contrast by $\sqrt{(1-p_D/2)/(1-p_D)}$. Dividing the two
retentions by these respective factors restores every contrast.
Both alternatives have legal retention probabilities in the test.
This is a counterexample within the enlarged instrument class.

Now take the external receiver's **tag 4** in the two-hold
analysis `--`, averaging all 24 inputs equally. Every remaining
turn preserves the two sectors. Only the travelling upper component
can give this tag. Its probability therefore scales with the
upper filter probability, while the cross terms scale with the
amplitude. The observed ready-to-wait ratio of the joint tag counts
is $J_i=g_i p_D/(1-p_D)$. Thus

$$
\frac{J_i^2}{u_i}=\frac{p_D}{1-p_D}.
$$

The competing halved-rate instrument changes the ready tag-4 count
by a factor $1/\sqrt2$ even after the adjustment. Each of the 36
cases recovers all three rates within $10^{-8}$ in the replay.
On the nine-move route the rates are .6456485, .6872893 and .7604287
for either sign. A tag-dependent change of relative efficiency
could defeat this last comparison.

## An independent prediction using two prices

Withhold tag 4. Assume instead that $g_i$ stays fixed for this row
across routes to one detector and $p_D=K p_0$ at each arrival
price. Then

$$
1/u_i=(1/p_0)/(g_i^2 K)-1/g_i^2 .
$$

Two prices determine the slope and intercept. At home 1 use
0–1–2–3–4–0–1 and 0–4–3–2–1–2–1. At home 2 use 0–1–2 and
0–4–3–2. The fitted gains are 1.5 and .6206897. Both give
$K=1.1777751$. At 1 the two longer trips predict $u_i=5.6269568$
on 0–1, which the held comparison gives. Lowering only that last
relative gain by 10 percent would change the result by 19 percent.

These comparisons separate detector efficiency from the local rate
on the stated records. They provide no transfer of elapsed time
between distant clocks. The same price response and trip history
can still be described by a local material clock.
