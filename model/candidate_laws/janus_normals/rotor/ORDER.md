# Can a sender tell which reference acted first?

**Janus Normals · changing reference · 1, 2a and 2b.** Yes, for the four specified alternatives on the tested contacts. The middle answer sets the second reference. Switching the order changed a prediction for the last page by more than the joint errors. Two additional draws of a native probe bin suffice to implement the ordered comparison. One cannot work in the class below. The final law remains open.

[Plan](ORDER_PLAN.md) · [Certificate](extension.py) · [Programs](programs.json) · [Python service](changing.py) · [Collider service](changing.mjs) · [Reader](order.py) · [Counts](order.jsonl) · [Checks](test_order.py)

## 1 · Changed contact rule

On 80 homes, home 8 sends its signed answer $v$ to home 0. Home 0 has its own first answer $p$. It checks $p$ at the middle question from home 3 and gets the signed answer $b$. It leaves the signal unread during that comparison. For the last question from home 8 the operation uses $p$ and then $b$ as references. All three pages reach 8 in order. The same contact structure acts at 4 to 12 and every other first-to-last contact. Other replies use the [local fallback](README.md#which-rule-do-the-homes-run).

Use the positive turn $F_p$ derived in the [tie search](README.md#integer-check). Require a linear response on the qubit description and its composition on an unread signal. The target response before the terminal question is $F_b F_p v$. **This composition is a design constraint.** We sought a finite repair that realizes it. The resulting experiment cannot establish that the unmodified reference law generates this response. The extra private draws affect no dependencies. The same settlement argument applies.

### Why one extra bin choice fails

Use $Z=5\phi^2$ and the earlier projection table $D$. A sign reader observes the chosen normal line, reverses the mean sign on pole reversal and uses no separate knowledge of the final request. Each extra draw chooses small with probability $\alpha=2-\phi$ and large with probability $\beta=\phi-1$. The draws are independent. After one extra choice allow **any rational conditional sign means** in $[-1,1]$ for each line. This includes ignoring the choice.

For an output direction $x$ and question $q$ write $Zq\cdot x=a+b'\phi$ with rational coefficients. Apply the linear functional $a+2b'$. On weights $\alpha,\beta,\phi\alpha,\phi\beta$ its values are $0,1,1,1$ respectively. Each of the five small projection lines contributes at most one, and each of the five large lines contributes at most two. The total is at most 15.

For $p=0$, $b=1$, $v=9$ and $q=8$ the required numerator is $(11+33\phi)/5$. This gives $77/5>15$. The [check](extension.py) obtains the numerator in integer arithmetic. That input and middle answer have positive probability. The functional uses exact coefficients, so the exclusion is about exact implementation. Arbitrarily precise rational approximations remain possible.

### How two suffice

For each line, choose three integers $l,m,r$ with absolute values at most $5,10,5$. Use conditional sign means $l/5,m/10,r/5$ for two small draws, one of each and two large draws respectively. The line's mean is
$$
 d_j=(\alpha^2l+\alpha\beta m+\beta^2r)/5 .
$$
A uniform index among five and one or two spare fair bits from the first extra draw suffice for the thresholds. Multiply by the orientation sign. The second report still compares the fresh question with the original pole.

The [12 programs](programs.json) cover $p=0$, $b=1,2$ and one sign of each input axis. Reduce other oblique pairs by a proper turn of the chart, transporting the sign of the private line as well. Reverse the input sign by negating the program. With parallel references take the leading native direction, with opposite ones the input. All 1,728 triples pass the 12 exact equations $Dd=Z(q\cdot F_bF_pv)_q$ and an independent coordinate check.

To calculate the right side, let $w$ be the native neighbour three forward advances around $p$ from $v$. Then $F_pv=2(p\cdot v)p-w$. Use the [one-turn table](search.py) on both terms. The solver only found certificates. Rechecking them uses integer operations and no optimizer tolerances. The number of independent extra bin draws is minimal within this specified class. The programs themselves need not be unique. An [alternative for longer sequences](WORDS.md) uses adaptive thresholds.

## 2a · What the last answer resolves

Predict from $p,b,v$ and hide the last page including its request. For the signed result $t$ score $u\cdot t$ with $u=F_b F_pv$. Its expected mean is $1/3$. Reading the passing signal between the turns with an independent uniform question and resetting to that answer instead gives $1/9$.

For each alternative $w$ score the projection of $t$ along $u-w$, or zero at equality. Since $|u|=|w|=1$, the ordered service predicts $|u-w|/6$ and the alternative predicts its negative. Each entry below gives the observed mean followed by the prediction in parentheses. The widths include rounding and cover all 16 means simultaneously at 95 percent under the [draw assumptions](ORDER_PLAN.md#2b--who-receives-the-comparison).

| Contact | Pairs | Along $u$ | Swapped | Old reference twice | New reference alone | Half-width |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 homes, pooled | 14,336 | 0.32750 (0.33333) | 0.03769 (0.03702) | 0.08437 (0.08049) | 0.07815 (0.07638) | 0.03004 |
| 8 to 0 | 20,480 | 0.33267 (0.33333) | 0.03738 (0.03718) | 0.08492 (0.08165) | 0.07239 (0.07684) | 0.02514 |
| 4 to 12 | 20,480 | 0.33335 (0.33333) | 0.03410 (0.03741) | 0.08309 (0.08141) | 0.07418 (0.07691) | 0.02514 |
| Other pairs on 80 homes | 450,560 | 0.33282 (0.33333) | 0.03748 (0.03723) | 0.08226 (0.08116) | 0.07685 (0.07673) | 0.00537 |

All four alternatives miss in every panel. The program was built to realize the ordered comparison. A direct sign table keyed to the three inputs is still an exact explanation.

## 2b · Who receives the evidence?

The local return to the sender contains the middle answer along with the first and last. Every eligible sender's receipt matched the full prefix in all 22,528 releases. For each complete sphere the two end collectors agreed and a separate enabled-order Python settlement matched the Collider book and digest. All 505,856 panel pairs enter the analysis. There is no selection by the returned answer. The saved rows align $p$ to 0 by a proper turn with $b$ as second anchor, falling back to $v$ and finally the first oblique chart direction for aligned inputs. This compression preserves all four scores.

This is evidence of an order-dependent response in the supplied apparatus. A direct classical implementation can answer all three pages without a traversal between measurement sites. A shared physical duration, a three-dimensional path and a coupling to a source all remain open.

## Replay

Set KERNEL as in the [first experiment](../RESULTS.md#replay). The verification and replay use the committed programs. The optional search may find other exact tables with different sample histories.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals
python -B -m "$m.extension"
python -B -m "$m.order" "$KERNEL" | diff "$d/rotor/order.jsonl" -
python -B -m "$m.order"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d"
~~~
