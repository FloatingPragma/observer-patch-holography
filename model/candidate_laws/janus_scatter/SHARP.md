# Can the next observer simply repeat the same quantum measurement?

**Janus Scatter · 2a · Observer measurements.** An observer can retain a direction from a previous comparison, or pass on a perfectly repeatable answer by preparing a new signal. These operations need care when interpreting a pair of successive replies. For one class of ordinary receipts the second reply and the next observer's check exclude the following interpretation in **any dimension**.

* On the same sector, every port $q$ asks a binary question with effects $(I\pm A(q))/2$, where $A(q)=q\cdot F$ is linear in the three coordinates of the unit direction. This is an operator identity on the sector, a stronger requirement than fitting a linear response to the available preparations.
* The peer receives the state after the square-root update of these effects, up to a change of frame that preserves the questions. No intermediate reset or change of observable is allowed.

Under these hypotheses the predicted disagreement on a random repeated axis is **at least 2.575 percent**. The executable service has zero disagreement. Even dropping the update hypothesis, sharp effects alone cannot give the second reply with that linear dependence. This locates a conflict in this particular interpretation of the service. It leaves larger descriptions without the operator identity open. The final law remains open.

[Comparison rule](../janus_turn/law.py) · [Reader](sharp.py) · [Replay counts](sharp.json) · [Checks](test_sharp.py)

## Three readings from one book

Use the positive comparison hand and ordinary openings. Each home at entry 1 reads its signed incoming direction $p$ and its signed first answer $m$ in each of the three pairs. A signed answer is the requested direction times the verdict. Keep $p\cdot m=-d$ with $d=1/\sqrt5$. Selection precedes the second request.

Let $t$ be the unit direction obtained by turning the transverse part of $p$ around $m$ through the law's positive fifth of a turn. The [pair probability](../janus_turn/ENTROPY.md#one-input-and-two-replies) gives the conditional mean of the second verdict at request $q$ as
$$
q\cdot(m+a t),\qquad
a=\left(\frac{\sqrt5-1}{4}\right)^2\frac{2d}{1-d}=\frac{\sqrt5-1}{8}.
$$
Repeating the axis of the first answer gives that answer with certainty. The other five axes have representatives $q_j=d m+2d u_j$ with the $u_j$ a regular pentagon perpendicular to $m$. Since $p$ is on the opposite pentagon, one representative $q_0$ has $u_0=-t$. This setting follows from $p,m$ alone. The axial and selected oblique means are
$$
\mu=1,\qquad h=d(1-2a).
$$

The second signed answer $b$ goes to a neighbour. Its next first comparison takes $b$ as its input. When the fresh request is on that same axis, either orientation, the signed answer equals $b$ exactly. The author reads that answer in the word received at entry 3. This test needs neither the private flag nor an unreported time.

## A bound using just six axes

Let $X=A(m)$ and $Y=A(q_0)$. Write $v_i$ for the six representatives $m,q_0,\ldots,q_4$. The matrices $v_iv_i^\top$ have Gram matrix with diagonal 1 and every other entry $1/5$. They form a basis of the real symmetric three by three matrices. Expand the symmetric product of $m,q_0$ in this basis. Testing against each basis element gives
$$
\frac{m q_0^\top+q_0m^\top}{2}
=\sum_i c_i v_i v_i^\top,\qquad
c_i=\frac{5(v_i\cdot m)(v_i\cdot q_0)-d}{4}.
$$
The coefficients sum to $d$. Two equal $d$ and the remaining four are $(\pm1-d)/4$. In particular $c_i/d\le1$.

Apply the linear map sending $v v^\top$ to $(v\cdot F)^2$ by taking symmetric products of the components of $F$. Put $g_i=1-\langle A(v_i)^2\rangle\ge0$ in the preparation just before the second request. Then
$$
1-\frac{\operatorname{Re}\langle XY\rangle}{d}
=\sum_i (c_i/d)g_i\le\sum_i g_i.
$$
Sharp questions have $g_i=0$. Axial certainty gives $\operatorname{Re}\langle XY\rangle=h$ by zero variance of $X$. The left side is then $2a>0$, impossible for sharp questions.

With a Lüders update, consecutive opposite answers at one axis have total probability $g_i/2$. Indeed the two effects commute and twice their product is $(I-A(v_i)^2)/2$. Independent uniform requests make the repeated axis uniform. Thus the mean repeat error $\eta$ satisfies $12\eta=\sum_i g_i$, giving $\eta\ge a/6$. The inequality also works without axial certainty. Cauchy–Schwarz on the centred operators gives
$$
12\eta\ge 1-\sqrt5\left[\mu h+\sqrt{(1-\mu^2)(1-h^2)}\right].
$$
Identify the axes separately for each pair before averaging. A direct sum over preparations gives the same inequality for pooled means, since the dot products and coefficients are the same in each frame.

The bound $a/6$ is attainable for this one conditional response. In the frame $m,t,m\times t$, choose $L$ with
$$
L^\top L=\begin{pmatrix}1&a&0\\a&1-3a/2&0\\0&0&1+a/2\end{pmatrix}.
$$
This matrix is positive definite at the stated $a$. Use the three Pauli matrices $\sigma$ and take $A(q)=(Lq)\cdot\sigma$ in the positive eigenstate of $A(m)$. The mean is $q\cdot(m+at)$. The squared lengths $|Lv_i|^2$ are one except at $q_0$, where the value is $1-2a$. These are valid effects at all twelve ports. This example concerns one preparation and need not realize all the law's conditional responses simultaneously.

## Replay on both settled screens

These are further readings of the [alignment releases](alignment.json). This is a retrospective check of the calculation. The archive was generated for another question. All authors at their first active entry contributed. For the opposite oblique class $p\cdot m=d$ the transverse coefficient is $(\sqrt5-2)/4$ and the selected pentagon changes. We retain both classes in the [counts](sharp.json). The table concerns the negative class used in the proof.

| Homes | Retained pairs | Positive axial answers | Positive answers at $q_0$ | Peer disagreements |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 3,603 | 595 / 595 | 376 / 591 | 0 / 571 |
| 80 | 28,514 | 4,644 / 4,644 | 3,150 / 4,768 | 0 / 4,888 |

Reverse a verdict when the request uses the opposite representative. The repeat column uses all six axes. Its denominator counts fresh requests at the peer on the axis it just received.

For orientation, use one-sided errors of 0.005 each for the three estimates on each screen under the ideal independent draws of this law. With $n$ successes out of $n$ the lower bound for the mean sign is $2(0.005)^{1/n}-1$. With no disagreements out of $k$ the upper bound for their probability is $1-(0.005)^{1/k}$. For $h$ add $\sqrt{2\ln(200)/n}$ to the sample mean on that axis by Hoeffding's inequality. Each pair uses distinct fresh draws, including the peer's request. Condition on the incoming directions and first replies. The selected response probabilities are then common within a class. A union bound costs at most 0.03 across both screens without independence between columns.

On 80 homes these comparisons give $\mu\ge0.99771$, $h\le0.36846$ and $\eta\le0.00109$. The bracket in the inequality is largest at the closest allowed means, since it is the cosine of their angular separation. The model requires $\eta>0.0031$ even with those allowances. On 20 homes the same finite bounds allow zero. The exact exclusion uses the law, independent of sample size.

## A test without operator assumptions

Compare two ways of asking about $q_0$ after the first signed answer $m$.

1. Ask immediately as the second request. The probability of a positive answer is $(1+h)/2$.
2. Repeat the axis of $m$ first. This gives $m$ with certainty. Ask about $q_0$ as the peer's next first request. The peer uses $m$ as a new input, so the positive probability is $(1+d)/2$.

The difference is $ad\approx0.06910$. There is no assumption here about Hilbert space, linear effects or a choice of continuous rotations. If a certain measurement preserves every later prediction and the transfer preserves the meaning and statistics of the next comparison, these probabilities must agree. Their difference excludes that conjunction. It cannot say which step changes the reading. The [Lean condition](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430) concerns preservation before reset. Perfect repeats alone cannot establish it across this contact.

The [same books](sharp.json) let the author make this comparison without reading a private flag. Take disjoint pairs of active entries, starting with 1 and 2, then 3 and 4 and continuing while both exist. At each start select $p\cdot m=-d$. Compare requests on the $q_0$ axis immediately with requests on the same axis at the peer after the intervening request was on the $m$ axis. Keep the latter arm by the requested axes alone, regardless of verdict.

| Homes | Positive immediately | Certain repeats | Positive after repeat | Difference in positive fractions |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 744 / 1,169 | 1,199 / 1,199 | 138 / 187 | 0.10153 ± 0.12820 |
| 80 | 15,441 / 23,707 | 23,480 / 23,480 | 2,866 / 3,921 | 0.07961 ± 0.02807 |

For each row with immediate and delayed counts $n_1,n_2$, the two-sided Hoeffding radius for the difference is $\sqrt{(1/n_1+1/n_2)\ln(200)/2}$. The arms use disjoint pairs of comparisons. Conditional on the earlier history the incoming directions may change, but the selected class, axis choices and verdict probabilities have the same distribution for every incoming direction. Each service sends the three pairs to distinct contacts. No subsequent first request is used twice. This gives independent categorical draws under the ideal law, and the bound conditions on the arm counts. Adding both error probabilities to the previous six costs at most 0.05. These are checks on the law's sampling predictions. The exclusion follows from the exact probabilities.

## The only second-verdict rule with that preservation property

Hold fixed the incoming direction, uniform independent requests, first-answer probabilities, certain repeats and the peer's use of the transmitted signed direction as its entire input to the next first verdict. Apply the same comparison to **every** $p,m$ of positive probability and every subsequent request $q$, with both orientations of a repeat. If inserting that repeat and the transfer is to preserve all these one-question predictions, then necessarily
$
\Pr(w=+1\mid p,m,q)=\frac{1+m\cdot q}{2}.
$
This fixes the conditional directional table. Discarding the private flag before the second comparison attains it. This says nothing about how many other implementations give the same table.

There is an exact cost. Write $c=(\sqrt5-1)/4$. At oblique $p,m$ the existing transverse amplitude is $a_x=2dc^2/(1+x)$ for $x=p\cdot m$. For uniform $q$ the mean total variation of the binary change is
$
\frac{a_x}{12}\sum_{j=0}^4 |2d\cos(2\pi j/5)|=\frac{a_x d\varphi}{3},
\qquad \varphi=(1+\sqrt5)/2.
$
The sign of the pentagon can reverse without changing the sum. There are five first answers of each oblique class with probability $(1+x)/12$ apiece. The aligned answer needs no change. Averaging gives **$1/(36\varphi)$**, about 0.01717, for every incoming direction. Since the earlier probabilities are fixed this is also the total variation of the joint table of requests and verdicts. It is the necessary and sufficient change to this table under the specified constraints.

The [route calculation](SIGNAL.md) then loses the signed orientation mean by reflection symmetry. Ties still occur with probability $4/9$ and their three signs still have product $U$. The predicted next mean route becomes $-(32/729)U$. Thus the sign comparison can in principle survive removal of the extra turn. This last prediction is a calculation for a modified operation. None of the archived Scatter counts is evidence from such a modified service.

## Consequence for the repair

The conflict arises before clock calibration. Merely enlarging the Hilbert space while keeping sharp linear port questions cannot fix it. Keeping these questions and an exact repeat would force the extra transverse term to vanish. Indeed the six sharp squares imply $(v\cdot F)^2=|v|^2 I$ for every vector by the same basis argument. A certain axial verdict then forces the mean vector to be the axial unit vector. A preparation followed by a fresh reset, extra effects outside the three-coordinate span, or a different comparison rule requires a separate test. The actual peer uses the transmitted signed direction as a new input.

Set `KERNEL` as in the [replay guide](README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter
python -m "$m.sharp" "$KERNEL"
python -m "$m.sharp" --report
~~~

Both majority series were replayed with independent Python settlement and checked against the complete book digests. The [archive](sharp.json) gives negative then positive counts for the immediate and delayed questions and for the intervening repeat. Its first-entry rows give the sign of $p\cdot m$, angle index, repeated-axis indicator, disagreement indicator and multiplicity. Indices −1 and −2 give the two axial signs. Otherwise the angle from $t$ is in tenths of a full turn up to orientation. Indices 5 and 0 give the positive and negative verdicts on $q_0$ in the negative class.
