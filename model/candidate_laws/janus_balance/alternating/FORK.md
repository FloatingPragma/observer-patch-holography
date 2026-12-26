# Can a contact settle both answers before the neighbour chooses?

**Only with a loss of contrast.** Home 0 can answer a neighbour's request for either a weak reading or a clock flag. If the choice can still affect the repair, the two full readings give a score of $2.177\pm .065$ on the pooled contacts. Two fixed answers with an unchanged final reader give at most 2. If each joint answer must also leave one bounded vector of sharp means, the best simultaneous strengths lie on a circle. A two-sign repair reaches that limit.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This is a timed choice on a **communicating** contact. It addresses conditioning and the clock. The separated composite experiment of OPH-05 remains open.

[Plan](FORK_PLAN.md) · [Service](fork.py) · [Two readers and replay](fork_trial.py) · [Counts](fork.json) · [Tests](test_fork.py)

A [reverse comparison](RETURN_CHOICE.md) replaces the vector assumption in one exclusion with a test on the earlier pair of signs. It also gives an explicit rival when only the separate signs can be checked.

The [stopped-book bound](../../janus/STOPPED.md) tests a different escape on ordinary Janus. It lets both homes choose when to answer. Its setting privacy condition fails here because the neighbour actually sends the choice.

## 1 · What is still open when the request arrives?

Use each directed contact once, including 0 to 1 on the 20-home sphere. Both directions follow the same rule with their own draws. Positions refer to a home's local book.

| Position | Author | What the partner can do |
| --- | --- | --- |
| 0 | Make an ordinary self comparison at port 4. | Receive the opening before the next report. |
| 1 | Either leave the decision open with a blank report on 0, or commit both signs on 1. | Receive the report before choosing. |
| 2 | Each home sends its choice for the opposite direction. | Use the first sign of an independent ordinary self comparison. Positive asks for weak, negative for advance. |
| 3 | Resolve the requested comparison, or read the requested sign from the joint report. | Recover that label from the product. |
| 4 | Choose a fresh terminal port, 1 or 11, and measure the remaining response. | Receive and check the new verdict at position 5. |

The choice can be changed at position 2 by reversing its private pole. On both charts the [test](test_fork.py) holds every earlier book and the incoming reports at the choice fixed. When the two committed signs disagree, the returned label switches and the final answer stays fixed. With the decision open, even the final verdict can change at the same question and ticket. This is a paired calculation on the code. The frequencies below use ordinary independent releases.

The arm, choice and final request use independent indexed draws. For a joint report the two pulses carry the weak label $s$ and the clock label $c$. Their product confirms the comparison. The deferred arm sends no such labels at position 1. Both use a fresh fair mask to send the answer as a product at position 3. Neither treats a receipt as another detection. Both repeat the final signed port and finish all ordinary copies and deliveries. The selector in each direction belongs to the opposite home's page at position 2. It enters just one launch.

## 2a · What the same average hides

Use a unit opening $v$ and the [forward comparison](PROOF.md). Put $m=M\cdot v$, $d=|M|^2$, $t=Lv$. The weak sign has mean $m$. Conditional on sign $s$, the next vector is $(t+sM)/(1+sm)$. The [other reading](WAIT.md) reports whether the clock advanced, with probability $p=(3+1/\sqrt5)/4$. Its mean sign is $b=2p-1$. Define

$$
N=t-2(1-p)v.
$$

Conditional on flag $c$ the next vector is $(t+cN)/(1+cb)$. For minus this is $v$, for plus it is the proper turn $Vv$. Forget either answer and the next mean is exactly $t$. No inspection of that mean, even over all opening ports, distinguishes the two operations.

A terminal sign $B_q$ has mean $u_q\cdot t$ before conditioning. The signed means $E[s B_q]$ and $E[c B_q]$ are $u_q\cdot M$ and $u_q\cdot N$. Here and below a strength of $\alpha$ for the weak comparison scales **both** its sign mean and its signed means by $\alpha$, preserving the unselected reading. This gives the marginals of a label flipped independently with probability $(1-\alpha)/2$. Use $\beta$ for the flag.

### First limit, even with arbitrary hidden memory

Suppose both possible labels and a response to each terminal question can be fixed using common prior randomness. The terminal response cannot consult which label was requested. At the two chosen ports the expression

$$
s(B_1+B_{11})+c(B_1-B_{11})
$$

equals $2$ or $-2$ on every assignment. This also covers randomized replies with that access restriction by including the random tapes. For $v=u_4$ the full readings instead predict

$$
S=1/\sqrt5+1/5+(5+\sqrt5)/10+(15+11\sqrt5)/50
  =1+13\sqrt5/25 .
$$

Even allowing unrestricted dependence on the choice on fraction $f$ of the common tapes gives $S\le 2+2f$. The full prediction therefore needs at least .08137 of the tapes to escape the restriction. This bound concerns possible implementations with the stated independent inputs. There is an actual message in this experiment.

**Exact limit for the terminal menu alone.** Write $a_q=\alpha M\cdot u_q$, $b_q=\beta N\cdot u_q$. Include the constant question with pair $(\alpha m,\beta b)$. A common prior table exists precisely when

$$
\max_q |a_q+b_q|+\max_q|a_q-b_q|\le 2 .
$$

Indeed, for each possible answer $z$ on a given question, the two signed masses are $(\alpha m+za_q)/2$ and $(\beta b+zb_q)/2$. On that answer the unnormalized product mean of the two labels ranges from the absolute sum of those masses minus the answer probability to the answer probability minus their absolute difference. These are just the four nonnegative cell constraints. Add the intervals for both answers. The allowed product mean ranges from $\max(|\alpha m+\beta b|,|a_q+b_q|)-1$ to $1-\max(|\alpha m-\beta b|,|a_q-b_q|)$. The single-label tables are valid by construction. A common point in the intervals determines one label-pair law. Draw each possible terminal answer conditionally on that pair using the corresponding table. Zero-mass branches are irrelevant.

The [exact check](test_fork.py) over every opening and every native sharp port puts the worst equal-strength width at $S$ before attenuation. Ports 1 and 11 already attain it on opening 4. Thus the largest common strength in this class is $2/S= .924746\ldots$. This allows a separate table per opening. Nothing here requires it to preserve mixtures of openings or serve another kind of question.

### Second limit, one response for future use

Now require a single vector of sharp means of length at most one after each joint report. This is the [bounded response premise](../DERIVATION.md#2a--six-comparisons-determine-the-full-bound). Six binary probabilities in isolation need not supply it. The following proof uses no matrix postulate for quantum measurements.

Write a weighted response as $(r,x)$ with $|x|\le r$ and use the bilinear form
$[(r,x),(s,y)]=rs-x\cdot y$. This is an algebraic test on probabilities. It defines no spacetime metric. Set

$$
U=(1,t),\qquad W=(m,M),\qquad C=(b,N),\qquad D=d-m^2 .
$$

The three rows are pairwise orthogonal in this form with squares $D,-D,-D$. For $U,W$ use $L^*M=M$ and $L^*L=(1-d)I+MM^*$. For $U,C$ the two rows $U\pm C$ have zero square since waiting and turning each preserve unit length. Finally $M\cdot N=bm$.

Let $R_{sc}$ denote the four weighted joint replies. Require their sum to be $U$, their signed sums $\alpha W$ and $\beta C$. For $D>0$ use orthogonal coordinates with $U$ on the positive first axis and $W,C$ on two spatial axes, all scaled by $\sqrt D$. Such coordinates follow by choosing an orthonormal basis of the negative definite complement of $U$. The inequality $|x|\le r$ then gives, for $k=\sqrt{\alpha^2+\beta^2}$,

$$
-[s\alpha W+c\beta C,R_{sc}]\le k[U,R_{sc}].
$$

Summing gives $k^2D\le kD$. Thus **$\alpha^2+\beta^2\le1$**. A single opening transverse in part to $M$ suffices. For an axial opening $D=0$ the two unattenuated labels can coexist since all reachable continuations give the same axis.

The converse has a short local rule. Use

$$
R_{sc}=(U+s\alpha W+c\beta C)/4.
$$

Every row has square $D(1-k^2)/16$ and nonnegative mass. For the latter use $m^2+b^2\le d+b^2<1$ at the present calibration. The sums are the required ones. The formulas are affine on unit-weight inputs so mixtures work as well. At $k=1$ with both strengths positive and $D>0$ the weighted rows are unique. Equality in the bound makes each row a nonnegative multiple of $U+s\alpha W+c\beta C$. Matching the three sums makes the four multipliers sum to one with zero $s,c,sc$ moments. They all equal $1/4$. The proof fixes the response given a joint report, leaving the implementation of the private draws free.

### A consequence for clock memory

For the joint service, use $\alpha=3/5$, $\beta=4/5$. These are supplied resolution choices. Draw $c$ with mean $\beta b$, then $s$ with mean $\alpha m/(1+c\beta b)$. Keep the spatial part of the corresponding row divided by its mass. The [implementation](fork.py) uses the [ordinary private signs](../SIGN_CHANNEL.md) and rational choices. The tests sum their probabilities on every opening and every native terminal question. The deferred choice uses the two original conditional laws separately.

How much information about the input phase survives even when both labels are retained? Hold the axis fixed. Two inputs with equal $m$ have the same probabilities for every label pair. Their weighted spatial difference on a branch is
$((1+c\beta)L-2c\beta(1-p)I)\Delta v/4$.
On the plane perpendicular to $M$ this is a scaled rotation. Its length factor follows by subtracting the squared axial component from the squared mass of the pure row at $m=0$. Summing over the four branches gives a total factor

$$
K=\frac12\sum_{c=\pm1}\sqrt{(1+c\beta b)^2-\alpha^2 d}
  =.845274\ldots .
$$

For a sequence of these same updates without other feedback the two conditional axial projections still match on each history. By induction the sum of lengths of weighted differences after $n$ uses is $K^n|\Delta v|$. This bounds the difference of any final mean from a sharp direction chosen using the entire label history. This calculation extends the update algebra. The releases use one joint step. A flag that advances an unmeasured hand without losing contrast cannot simply be reused while also measuring that hand.

## 2b · Comparison on settled books

The two readers at the ends of each contact use their own sent and directly received pages. They must agree on arm, choice, terminal question and both verdicts. The [second implementation](fork_trial.py) starts from the older reflected conditional table, uses independent pole cuts on the indexed draws and verifies all replies and copies. It checks all three service orders on the first release of each chart. The [receipt](fork.json) records the atlas and book digests, seeds and all outcome counts.

Across 1,024 complete 20-home and 128 complete 80-home releases, all 92,160 directed contacts reached the terminal reader. The intervals below use the [reserved simultaneous 95 percent bounds](FORK_PLAN.md) rounded up. They assume independent indexed tickets. The aggregate score uses four times the signed product on every launch in the arm, so unequal cell counts need no fitted correction.

| Request and terminal port | Deferred forecast | Deferred mean | Joint forecast | Joint mean |
| --- | ---: | ---: | ---: | ---: |
| Weak, 1 | .4472 | .4482 ± .0323 | .2683 | .2913 ± .0323 |
| Weak, 11 | .2000 | .2047 ± .0324 | .1200 | .1032 ± .0322 |
| Advance, 1 | .7236 | .7245 ± .0324 | .5789 | .5780 ± .0322 |
| Advance, 11 | −.7919 | −.7959 ± .0322 | −.6335 | −.6223 ± .0324 |
| Whole arm | 2.1628 | 2.1770 ± .0646 | 1.6008 | 1.5935 ± .0645 |

The 45,986 deferred launches exclude the fixed-answer explanation. The 46,174 joint launches agree with the attenuated prediction. The distinction between the two ceilings matters. A reader that needs only the terminal menu can retain more contrast than a single bounded vector can. The full response statement comes from the proof and exact algebra checks. The two measured ports alone do not certify its hypotheses. This experiment supplies neither a duration in seconds nor a particle identification.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.fork_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_fork.py
~~~
