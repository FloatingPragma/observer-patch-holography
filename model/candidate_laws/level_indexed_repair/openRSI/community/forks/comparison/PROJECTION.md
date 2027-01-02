# A detector for the signs at 33 and 38

**2a and 2b · A calibration test for the [optical comparison](OPTICAL.md).** Keep only four bits per completed trial, the last inward replies from 96, 0, 35 and 37. Hide both central last doors. On seven schedules those four bits predict both observers' signed path comparisons and all contact frequencies. The signed readings distinguish orientations that the unsigned areas leave open. On this calibration **all six local angles are acute and each changes across all seven schedules**.

There is a separate check on the same histories. Each observer uses just its three single-contact frequencies to predict the ratio of their turn counts. Both predictions pass on all seven schedules. On D2 the prediction at 38 fails even though the measured ratio is identical to D47's.

[Exact detector replay](projection.py) · [Seven surveys and books](seven.py) · [D2 control](FRAMES.md) · [Reference law](../../../../SPEC.md)

## Two scores for one pair

Use the settled seventeen-worker Level 2 preparation with seed 1492, 14 million at 58 and one travelling surplus, as in [FRAMES](FRAMES.md#three-readings). The laboratory grants at 33 and supplies the replacements at 1, 37 and 7 on their own collector issue counts. Each completed trial counts once. Match directed payment ordinals and keep previous reports for arms not visited. The laboratory supplies the cleared cuts. On the shared link each end can use the other end's disclosed last door to determine a mark. Each three-link table is local in its choice of contacts. It need not be available from a single book in isolation. All results concern the closed periods certified from the books. The predictions below are retrospective holdouts on the same records.

Orient all three arms outward at the observer making the comparison. Mark an arm if either end last paid the other. For a pair of arms $i,j$ record two scores.

* If exactly one is marked and the observer's own last payment went along it, score one for plus and zero for minus.
* Otherwise give both scores half the number of marks on this pair.

These are bounded scores on ordinary records. There is no random draw. Write $p_i$ for a single mark frequency, $p_{ij}$ for the frequency of both and $d_{ij}$ for **half** the mean difference of the scores. The sum of the means is $p_i+p_j$. The new information comes from the direction of the last payment.

Test a Hermitian matrix $K$ in these local signs. Give it diagonal $p_i$, use its principal minors for joint mark frequencies and interpret the score means as $w_\pm^* K w_\pm$ for $w_\pm=(e_i\pm e_j)/\sqrt2$. This last identification is part of the calibration. It fixes the relative sign convention of the two detector outputs. Necessarily
$$
 \operatorname{Re}K_{ij}=d_{ij},\qquad
 (\operatorname{Im}K_{ij})^2=p_i p_j-p_{ij}-d_{ij}^2 .
$$
At each of 33 and 38 on every one of the seven schedules the second expression vanishes for each pair and $d_{ij}>0$. Hence **even complex phases leave just one local matrix** in this detector convention. The direction with the higher score is the sum. Interchanging plus and minus would reverse the inferred sign.

At 38 on D2 take the arms to 33 and 37. The second expression is
$$
 -371280238/1669431964225 .
$$
This excludes the joint reading even for a complex matrix. The [Hermitian fit to the unsigned D2 reports](FRAMES.md#what-can-still-represent-the-unsigned-reports) did not include this pair of scores.

## Predicting the scores before seeing the doors

Order the five links as $33\to96,33\to38,33\to0,38\to35,38\to37$. Reverse the sign of the shared link when reading the **local** triple at 38. Let $Y$ be the subset of four exterior tips that last paid inward. For each $Y$ form
$$
 B=\begin{pmatrix}1&1&1&0&0\\0&-1&0&1&1\end{pmatrix},
 \qquad F_Y=[B^T,E_Y],\qquad P_Y=F_Y(F_Y^TF_Y)^{-1}F_Y^T ,
$$
where $E_Y$ consists of the coordinate columns for those tips. The all-inward set cannot occur. Each remaining $P_Y$ is an orthogonal projection of rank $2+|Y|$. It fixes both signed rows of $B$ viewed as column vectors.

For a completed report let $T$ denote the [signed path matrix](FRAMES.md#the-signed-comparison). Its diagonal is the five marks. In the outward signs of a local triple the off-diagonal entry $T_{ij}$ is one when the local last door was $i$ and $j$ is unmarked, zero otherwise. Indeed the path from the far end of $j$ cancels the centre path if it came inward. If $j$ is unmarked, that end goes out of this branch. Thus the two local scores are exactly $w_\pm^T T w_\pm$ in these signs. No symmetry of an individual $T$ is needed.

**Conditional prediction.** Given $Y$, use equal probabilities for the legal pairs of central doors. The [joint entropy test](TOGETHER.md) explains the counting rule. On the seven schedules the measured report law has exactly this property. Under this rule, for every pair of ordered index sets $I,J$ of equal size, both in increasing order,
$$
 E[\det T[I,J]\mid Y]=\det P_Y[I,J]. \tag{1}
$$
In particular $P_Y$ predicts the conditional means of the two scores. The replay compares the prediction with the paths after revealing the doors.

Here is a proof extending the [mixed path count](../../loop/PATHS.md#path-counts-including-mixed-minors). Write $R$ for the marked links. They consist of $Y$ and two other links, either one exit on each side or the shared link and one exit. Each choice fixes the two doors. These are exactly the square submatrices $F_Y^T E_R$ of nonzero determinant, which is then $\pm1$. Indeed expanding along the coordinate rows requires $Y$, and the two remaining incidence columns must be independent. The count is
$$
 Z(Y)=\det(F_Y^TF_Y)
$$
by Cauchy–Binet. Each path column uses only $R$, preserves divergence at both centres and traverses a tip in $Y$ only on that tip's own contrast. Therefore $F_Y^T T=F_Y^T$ and
$$
 T=E_R(F_Y^TE_R)^{-1}F_Y^T .
$$
For any five by five matrix $X$, the determinant lemma gives
$$
 \det(I+XT)=\frac{\det(F_Y^T(I+X)E_R)}{\det(F_Y^T E_R)}.
$$
Weight by the squared denominator and sum by Cauchy–Binet. Division by $Z(Y)$ gives $\det(I+XP_Y)$. Comparing coefficients of the entries of $X$ proves (1).

## Why the prediction survives pooling

Form $K=E P_Y$ using only the exterior report distribution. The claim here is stronger than averaging (1). On the seven schedules,
$$
 E[\det P_Y[I,J]]=\det K[I,J] . \tag{2}
$$
This does not follow just from uniformity of the central doors. The additional premise, checked by the [seven replays](seven.py), is
$$
 \Pr(Y)\propto Z(Y)\prod_{i\in Y}x_i,\qquad x_i=r_i/(1-r_i),
$$
where $r_i$ is the return fraction at tip $i$ on calls from its parent. These rates enter the proof. The predictor uses the observed $Y$ table directly.

To show (2), put $F=[B^T,E_{\rm tips}]$ and $D=\operatorname{diag}(0,0,1/x_{96},1/x_0,1/x_{35},1/x_{37})$. Expand
$$
 \det(F^T(I+X)F+D)\prod_i x_i
 =\sum_Y\det(F_Y^T(I+X)F_Y)\prod_{i\in Y}x_i
$$
in the four diagonal entries of $D$. The all-inward term vanishes by rank. Divide by the same expression at $X=0$. The right side becomes $E\det(I+XP_Y)$ and the left side is
$$
 \det(I+X F(F^TF+D)^{-1}F^T).
$$
Linear coefficients identify the matrix multiplying $X$ as $K$. All other coefficients give (2). Thus the same positive contraction describes every signed minor. It also equals the independently calculated work response on these schedules.

Of the 251 nonempty pairs of equal-size index sets, 31 give principal minors and 220 give other signed comparisons. Each is checked on all 15 conditional classes and on the pooled reports. They are algebraically related. On D2 the conditional tests miss 511 entries across those classes, and the matrix formed from the exterior table misses all 251 pooled entries. This last failure concerns $E P_Y$ computed under the uniform-door hypothesis. The [work matrix](FRAMES.md#the-response-used-for-the-prediction) has a different pattern of misses.

In the language of fermionic occupation measurements, the principal minors give the joint occupation probabilities and the mixed minors have the determinant form of number-conserving quasifree correlations. Each conditional projection has the fixed-particle-number form of a Slater determinant. The additional evidence here consists of the signed path readings and the two scores, all on the same records. Those readings admit this representation at one cut. A general signed minor is a score, not a probability. This construction supplies neither coherent changes of apparatus nor a Born sampler. [Successive reports](NEXT.md) test a separate update hypothesis.

## Two independent predictions of one turn ratio

Hide the calls, return counts and last doors. For either local triple use only its three single mark frequencies. In outward signs the local block fixes the all-ones vector since $P_Y$ fixes the corresponding row of $B$. The three row sums therefore give the real symmetric entries
$$
 x_{ij}=\frac{1-p_i-p_j+p_k}{2},\qquad \{i,j,k\}=\{1,2,3\}
$$
in local order. These equal $d_{ij}$ on the seven schedules. They are positive. Use
$$
 \widehat r_i=p_i-\frac{x_{ij}x_{ik}}{x_{jk}} .
$$
To see why, eliminate the three branches of the local star in the [work equations](FRAMES.md#the-response-used-for-the-prediction). For effective branch returns $r_i$ the local matrix is $\operatorname{diag}(r_i)+vv^T/\sum_i v_i$ with $v_i=1-r_i$. Indeed the centre has remaining diagonal $3-\sum r_i$ after elimination, and each link contrast has coefficient $v_i$ on it. The displayed subtraction cancels exactly the rank-one part.

At 33 predict $r=\widehat r_{38}$. At 38 predict $r=1/(3-\widehat r_{35}-\widehat r_{37})$ by balance of its outgoing turns. Use the ratio of completed turns at 38 to those at 33 as the check. Each turn is three issues on that observer's own book. One turn at 33 sends one call to 38, and one turn at 38 sends one answer to 33. Use closed periods ending at matched directed payment ordinals. The ratio of replies to calls on this shared link is counted at both ends. This is a comparison of local records with no elapsed-time or frequency calibration.

| Schedule | Both predictions | Replies per calls in 38's closed branch period |
|---|---:|---:|
| A47 | $329/710$ | $15463/33370$ |
| D47 | $329/703$ | $15463/33041$ |
| F | $658/1357$ | $658/1357$ |
| G | $658/1357$ | $658/1357$ |
| H | $2961/5942$ | $2961/5942$ |
| I | $4277/9314$ | $4277/9314$ |
| J | $5593/11699$ | $5593/11699$ |

The replay also checks the conditional fraction of cuts where 38 last paid 33 among those where 33 did not last pay 38. It gives the same ratio on these schedules. At D2 the measured turn ratio and 33's prediction are both $329/703$. The single frequencies at 38 give $23488950091828515/50231386542438109$ instead.

## A changing local sky under the signed calibration

For a candidate incoming sky take the normalized local dot products $d_{ij}/\sqrt{p_i p_j}$. Their sign is positive in the stated detector convention. Every pair has seven different squared cosines. In particular F and G have the same measured turn ratio. The squared cosine between the shared arm and 0 at 33 changes from $0.067217$ to $0.067635$, and between the shared arm and 37 at 38 from $0.066059$ to $0.066054$, rounded down within $10^{-6}$. The turn ratio alone cannot predict the sky in this calibration.

Assume also the [optical transfer conditions](OPTICAL.md#one-necessary-comparison), now allowing changing incoming skies. If the survey angles at each end use **the same signed detector** as its local angles, then $h_A=R_A$ and $h_B=R_B$ on each schedule. Hence the two shared openings $s_A,s_B$, measured as one minus the cosine between incoming and outgoing propagation, satisfy $\sqrt{s_A s_B}=2$. Each is at most two. Both directions must therefore reverse locally, and the optical equations require $b/a=r$ for the two positive turn-to-frequency multipliers. Conversely taking that relative conversion and opposite propagation in each frame realizes the two triples by rotations. The shared survey directions can be placed opposite one another, with an arbitrary relative rotation around their line.

[Two short intervals](TICKS.md) show which fixed local counters implement this ratio over whole cycles and what can separate them within a cycle. This last step supplies an angular identification and transparent transfer. Interpreting $b/a=r$ as a physical frequency conversion would need independent clock evidence. The paid turns and detector scores establish a finite comparison of records. They leave the spatial meaning of the inferred angles, motion and a gravitational response open.

Run `python3 -IBS projection.py`. It replays the seven surveys and the D2 control with exact fractions.
