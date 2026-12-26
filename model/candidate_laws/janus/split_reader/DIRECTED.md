# What does the order of the questions reveal?

**Janus v1 · 2a · Plan before the new releases.** The [first test](README.md) combined both orders of each question pair. Equal mixing can hide differences between the two orders. Products also lose the distinction between opposite poles. This test looks for both effects in the signed pages. The final law remains open.

## What to read

Use the [pinned Collider](../pinned.mjs) and [full pages](books.mjs) for 1,024 ordinary 80-home settlements at seeds 44091000 through 44092023. Compare the final copies at homes 0 and 79. Count each author once in each settlement. Check the first and last books against the Python law and retain the digest of the complete series.

For the second and third pages of one author, write $i=q_2$ and $j=q_3$. Keep all 144 **ordered** pairs separate. Record the count and sums of three signs

$$
R=w_2w_3,\qquad B=w_2x_3,\qquad Y=y_3 .
$$

A missing pair fails the design. Use the [frozen table](forecast.json) from the earlier experiment. The six representatives are 0, 1, 4, 5, 8 and 9. Assign each label $i$ its axis $a(i)$ and sign $s_i$, positive for a representative and negative for its opposite. On representatives let $H$ have positive entries for distances zero and two, negative entries otherwise.

## Two independent choices of previous labels

Suppose the third probe has a distribution depending only on the current request $j$. For each of the twelve requests let $p_k$ be its probability on axis $k$ and $d_k$ the probability of the positive pole minus the probability of the negative pole on that axis. Under the Janus sign comparison a probe with sign $t$ on axis $k$ gives

$$
B=s_i t H_{a(i)k},\qquad Y=s_j t H_{a(j)k},\qquad R=BY .
$$

Use the six positive previous labels as one panel and the six negative ones as another. In each panel form vectors $r,b$ of the means of $s_i R,s_i B$ in axis order for fixed $j$. Write $D_j$ for the diagonal matrix with entries $s_jH_{a(j)k}$. Then $r=HD_jp$ and $b=Hd$. Since $H^2=2H+4I$, estimate

$$
p=D_j(H-2I)r/4,\qquad d=(H-2I)b/4 .
$$

Keep both panels and all estimates, even negative probability estimates. The [cancellation proposal](CANCELLATION.md) predicts $p_{a(j)}=\sqrt5/(\sqrt5+5)$, the other five entries $1/(\sqrt5+5)$ and $d=0$. The raw mean of $R$ is predicted to be $s_i s_j(2Q)_{a(i)a(j)}$ for $Q=(I+(H-I)/\sqrt5)/2$. The other two raw means are zero.

## Two alternatives

* **Different replies on exchange.** Choose the axes represented by $a=5,b=8$. Replace $2Q$ by $T=2Q+Q(e_ae_b^\top-e_be_a^\top)Q$. Its symmetric part stays the same. Score $s_i s_j R$ across the four sign choices on this pair, keeping each direction separate. The alternative predicts $H_{ab}/\sqrt5+1/5$ for $5\to8$ and $H_{ab}/\sqrt5-1/5$ for $8\to5$. The original predicts $H_{ab}/\sqrt5$ for both.
* **Unequal opposite poles.** When the aligned axis is drawn, select its pole in the direction of the current request. Leave the other axes fair. All products $R$ stay unchanged. Pool $Y$ by current request only. This alternative predicts $\sqrt5/(\sqrt5+5)$ for each of the twelve means, against zero.

## Error budget

Use one simultaneous 95 percent family of 734 intervals. Include 432 raw means, 288 entries of $p,d$, two directed contrasts and twelve current-request means. For a linear combination of disjoint cell means with coefficients $c_\ell$ and counts $n_\ell$, use the two-sided Hoeffding half-width

$$
\sqrt{2\log(40\cdot734)\sum_\ell c_\ell^2/n_\ell}.
$$

Use count weights for pooling. Exclude an alternative only if at least one of its specified contrasts misses its prediction. Report misses for the original prediction as well. This bound conditions on the requests and assumes independent ideal trials across authors and releases. Overlap between intervals requires no independence. Fixed seeds test a replay. Agreement cannot establish exact equality or select between different samplers with the same response distribution.

## Can an actual probe give the unequal replies?

Yes. The skew term has zero diagonal and entries of magnitude at most $1/5$. To check the bound, use $Q_{ii}=1/2$ and $|Q_{ij}|=1/(2\sqrt5)$ off the diagonal. The entry at $a,b$ is $1/4-1/20$. Every other off-diagonal entry apart from its reverse contains at most one diagonal factor. Thus $T$ has the signs of $H$. Every column belongs to the range of $Q$, so $HT=(1+\sqrt5)T$.

For a representative request $j$, take the axis probabilities $p=|T_{\cdot j}|/(1+\sqrt5)$ and split them equally between opposite poles. Then $HD_jp=T_{\cdot j}$. The $j$ entry is both the sum of the probabilities and one. For the opposite request keep the probabilities and reverse the signs of the means. This gives a normalized cancellation fixed point for each request. The [checks](test_directed.py) sum the pole probabilities in both signed orders for all 144 pairs. The alternative separates the fixed point condition from the reciprocity premise.

## What the two homes received

The [81,920 comparisons](directed.json) cover every ordered pair, with 503 to 642 readings per pair across releases. Each row gives $i,j,n,\sum R,\sum B,\sum Y$ in order. The SHA-256 covers the complete series of book lines with one line feed after each. All 734 intervals contain the cancellation predictions.

| Previous axis to current axis | Signed sum / count | Simultaneous interval | Skew prediction |
|---|---:|---:|---:|
| 5 to 8 | −1012 / 2322 | [−0.5300, −0.3417] | −0.2472 |
| 8 to 5 | −1044 / 2330 | [−0.5420, −0.3541] | −0.6472 |

Both orders exclude the specified skew. The twelve current-request means of $Y$ range from −0.0150 to 0.0238 with half-widths below 0.0555. Each excludes the aligned-pole bias of 0.3090. Across the two panels the aligned axis estimates range from 0.2827 to 0.3484 and the others from 0.0823 to 0.1928. The 144 estimated opposite-pole differences range from −0.0911 to 0.0681 with half-widths below 0.1192. Smaller biases and departures from reciprocity remain possible. The estimates use the assumed Janus sign comparison. They give no independent physical calibration of its axes.

## Replay

From the repository root, set `KERNEL` as in the [book replay](README.md#replay). The report prints the mean, half-width, prediction and any alternative for every interval.

~~~sh
d=model/candidate_laws/janus/split_reader
m=model.candidate_laws.janus.split_reader
node "$d/books.mjs" "$KERNEL" 44091000 1024 full | python -m "$m.directed" | diff "$d/directed.json" -
python -m "$m.directed" --report
python -m pytest -q "$d/test_directed.py"
~~~
