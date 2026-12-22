# Same release rate, different work answers

**On its first question, observer 6 can receive the same payment
at the same rate and record different work labels.** Those labels
predict a shift in the chance of a tick on its next question.
This comparison uses the same freely offered cancellation for all
three readings.

[Calculation](release_clock.py) · [Exact probabilities](release_clock.json)
· [Fresh draws](release_sample.py) · [Counts](release_sample.json).

## 2a · What the two receivers compare

On L0 set all prices to 3 and open all edges blank. Give 0 and a
third home $j$ doubles and give 6 a vacancy. All other loads are
single. Also reverse all deviations. Use the two preparations
$(e_1\pm i e_2)/\sqrt2$ at 0, $e_0$ at 6 and $e_4$ elsewhere.
Use all offers, both settings, every ready and waiting answer.
The [quiet control](SECOND_QUESTION.md) reverses just the deviation
at 6. Its probability of a release is zero.

On the first question of 6 score a hit for a strict 0–6 comparison.
On a hit 0 and 6 compare the two price changes and each receives
a work answer. Record the frequency of label 1 at 6 both per hit
and per opening. Also record the ready answer on 6's second
question, even if the first was a miss. No other home supplies a
clock reading to 6.

## 1 · What can happen before the detector fires?

Until 6's first question only 0 and $j$ carry deviations outside
6, and these have the same sign. Every reserve is at the floor.
There is no funded transport, face change or reserve payment before
that question. The [earlier replies of 0](SECOND_QUESTION.md)
therefore have exactly the same law as with three like signs.
The calculation checks the equality of their probability maps.
The only possible cancellation on the first question of 6 is at
0–6. All other offers leave 6 on its original ground ray.

Let $q$ be the average readiness of 0 from those earlier replies,
$p_0$ the ground readiness at 3, and $H$ the probability of a hit.
Among all questions of 6 the two settings of 0–6 together have
weight $26/165$. Thus

$$H=(26/165)p_0q.$$

A hit turns the two deviations into singles. Their load cost drops
by two, the edge cost rises by one and each reserve rises by a
half. At $j=4$ the change in $H$ on reversing the opening phase is
.00004467058 in the order $+i$ minus $-i$. At $j=1$ or 13 it is
exactly zero. The amount paid on a hit is always the same.

## 2a · The work detector predicts the next clock reading

The **noisy work label** is a measurement of the hand's score.
It is distinct from the **reserve payment**. Define $r$ as the
probability of score one on the hand arriving at 6 before that
measurement, conditional on a hit. There are only triplet inputs.
The strict doublet sign does not act on them. The link starts blank.
The receiver gets the hand from 0 after its ready filter $R$ and
one of the two port turns $U_b$. Writing $P_1$ for the score-one
projector and $\bar\rho$ for the averaged input at 0 gives

$$
r=\frac{1}{2q}\sum_{b=0,1}
\operatorname{Tr}(P_1 U_b R\bar\rho R^\dagger U_b^\dagger).
$$

The [detector strength](../SPEC.md) is $\eta=.6$. Its conditional
probability of label 1 is $L=(1-\eta)/3+\eta r$. Thus the receiver
can infer $r$ by counting work outcomes. At $j=13$ the hand of 0
never turns before the first question of 6. The two input rays give
identical $q$ but different $r$ because the turn on 0–6 itself
mixes scores.

To predict the next answer, average over the subsequent sharp
phase measurement. A score-one component stays at that score.
A ground component yields tag 0 or 3, each preparing equal ground
and upper weights. Write $p'_0,p'_1,d'$ for the ground, score-one
and upper ready probabilities at the paid price 3.5. No intervening
event can change 6 before its next question. Thus

$$
P_6(\text{ready on question 2}) =
(1-H)p_0 + H\left[r p'_1 +(1-r)(p'_0+d')/2\right].
$$

The first term includes all misses. An independent sum over the
[complete instrument](../quantum/instrument.py), retaining every
work and phase branch at both homes, agrees to $10^{-12}$.

| $j$ | Opening | Release $H$ | Work 1 per release $L$ | Work 1 per opening | Second ready |
|---|---|---:|---:|---:|---:|
| 4 | $+i$ | .11527726 | .72774916 | .08389293 | .83208381 |
| 4 | $-i$ | .11523259 | .69599807 | .08020166 | .83220215 |
| 1 or 13 | $+i$ | .11528489 | .72842065 | .08397589 | .83208148 |
| 1 or 13 | $-i$ | .11528489 | .69966133 | .08066038 | .83218979 |

Reversing all deviations leaves the table unchanged. The two
orientations of 0–6 are equally likely and the strict comparison
makes the same two payments for either initial ordering.

### Direct draw check at 13

Use doubles at 0 and 13. The first question of 6 is the only
address needed. Before it, every comparison involving 0 is
blocked or acts by a scalar on the score-one ray. Questions
elsewhere cannot affect either participant. Draw one integer
uniformly from 0 through 164. The two 0–6 load settings correspond
to 0 through 12 and 13 through 25. Count any other address as
a miss. On either selected setting execute the unmodified
comparison with fresh draws, retaining waits and both detector
answers. This samples the exact marginal. No common scheduler
time or completed sphere archive is used.

| Launch | NumPy seed | Openings | Releases | Work 1 at 6 |
|---|---:|---:|---:|---:|
| $+i$ | 202621901 | 49,152 | 5,718 | 4,167 |
| $-i$ | 202621902 | 49,152 | 5,753 | 3,993 |

The prespecified difference in work-1 frequencies **per opening**
is .003540 with independent binomial standard error .001760.
The prediction was .003316. Among releases the frequencies are
.72875 and .69407. The sample checks the work prediction.

### A clock prediction from the counted records

Let $G$ be the frequency of label 1 per opening and
$M=(p'_0+d')/2$. Write $\nu=(1-\eta)/3$. Eliminating the
unobserved score probabilities gives

$$
P_6=p_0+aH+bG,\qquad
b=(p'_1-M)/\eta,\qquad a=M-p_0-\nu b.
$$

The [Lean proof](DetectorReadings.lean) checks this identity
including zero release rate. It also proves that at equal $H$,
more work-1 answers imply fewer second ticks whenever
$(p'_1)^2<p'_0d'$. The [ready calibration](PAIR_ENERGY.md)
gives .731616 versus .760429 in the model. The implication
assumes the detector and ground reset probabilities above.

As a secondary comparison, apply this formula to the two counted
records. A trial scores $a$ for release plus $b$ for label 1.
Since the latter requires release, its combined score has second
moment $a^2H+(2ab+b^2)G$. With the calibration fixed,
[propagating the sampling errors](release_sample.py) gives a
predicted difference of −.00015144 with standard error .00006407.
This agrees with the exact −.00010831. The sample contains only
first questions. The second tick is an inference from those counts.

### How much of that first record must be matched?

At $j=13$ even selecting the **same work answer** leaves information
about the launch. Among hits with work answer 0 at 6, compare the
fraction of sharp tags in $\{0,3\}$. The incoming triplet has no
upper component. Those tags therefore identify its ground component
at the sharp measurement. Bayes' rule gives the conditional fraction

$$
\frac{(1-r)(\nu+\eta)}{\nu+(1-r)\eta}.
$$

For $+i,-i$ this gives .04343 and .24643. Summing the two settings
in the [same counts](release_sample.json) gives 41/819 and 206/922.
This is a secondary check selected after the sample. Waiting for a
second question could still distinguish the preparations on a
sample matched only by work.

In contrast, **fix the accepted setting and the sharp tag at 6**.
Then every finite sequence of subsequent fresh answers has the
same conditional law on the two preparations, on their common
support. Here is the argument for this specific first-question hit.

1. Before that question the phase at 0 cannot affect any earlier
   reply. On the score-one input both filters act by scalars and
   there is no affordable turn. The first hit probability is also
   independent of the phase. The receiver is still in its initial
   ray, so tag selection at fixed setting cannot bias the earlier
   replies elsewhere.
2. On this pair of triplet inputs the strict sign is the identity.
   The [native operation](../candidate.py#L308) applies local turns
   and exchanges the hands. At fixed setting the incoming hand of 0
   comes from 6 and has an independent detector distribution. The
   two prices, loads and edge changes agree in both preparations.
3. At 6 the specified sharp tag leaves exactly its rank-one ray,
   irrespective of the earlier work answer. Thus on the selected
   histories all inputs relevant to the next lottery have the same
   distribution. Induct on the next offer and its answers.

This excludes an additional signature of the launch in *new*
readings after matching that record. The result permits a remote
observer to learn the earlier outcome by delivery of a copy. It
also permits a response mediated by the unmatched tag. It requires
the ordinary lottery, with no controller acting on the earlier work
label, and does not extend to entangled inputs or other preparations.

## 2b · What the two readings establish

The common event identifies the two departing signs and both
payments. The local work measurement explains a later clock
difference without changing the travel path, release rate or
payment per event in the 13 comparison. This tests a premise of
[OW-08](ENCOUNTER.md) and a clock control for [OW-03](CLOCK_CONTROL.md).
A residual edge and the two payments still account for the energy.
No outgoing radiation, electron identity or rest-frequency
calibration follows from a score label.

From the repository root reproduce both checks with

~~~sh
python -B -m model.candidate_laws.duet.openwave.release_clock
python -B -m model.candidate_laws.duet.openwave.release_sample
~~~
