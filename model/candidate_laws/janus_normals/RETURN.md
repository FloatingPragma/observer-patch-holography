# Can an observer predict a return through two changes of direction?

**Janus Normals · return service · 1, 2a and 2b.** Yes, on the specified contacts. On 80 homes one component changes sign on its way back. The two turning services resolve this reversal. On 20 homes neither resolves it. The comparison counts operations on a prepared instrument. The final law remains open.

[Plan](RETURN_PLAN.md) · [Local repair](return_net.py) · [Collider change](kernel.py) · [Reader](returns.py) · [Counts](returns.jsonl) · [Independent checks](test_returns.py)

## 1 · What crosses a contact?

Home 8 sends its first answer $v$ to home 0. Home 0 sends its own first answer $p$ to 4. With both in hand, 0 applies the [paired comparison](PAIRED.md) with reference $p$ to the newly received $v$ and sends the result $r$ to 3. Keeping $p$, home 0 uses $r$ as current direction for the reply $t$ back to 8. This describes the 80-home chart. On 20 homes the same roles are played by 2, 0, 1 and 5.

The change applies to each contact from a sender's first door into a receiver's last. Only the second comparison there needs a new dependency. Every first answer is enabled independently. Then every second and third answer can finish. Each receipt slot still gets one prefix. The same induction as in [Janus](../janus/SPEC.md#settlement) proves termination, agreement and order independence given the input draws. The Collider computes all first replies before the rest. The second implementation runs one enabled action at a time and includes three orders across releases. Neither schedule is used as a clock.

## 2a · Predict before the last two questions

At fixed $p$ the response $T=T_p$ preserves the first projection. In the plane of the [planned axes](RETURN_PLAN.md) its complex multiplier is $z=1/2+ih\tan(\pi/5)$. Here $h$ denotes the choice of hand. Averaging over the twelve fresh measurement axes costs a factor of three each time because their mean outer product is $I/3$. Thus
$$
 \mathbb E[r\mid p,v]=Tv/3,\qquad
 \mathbb E[t\mid p,v]=T^2v/9 .
$$
The second equality uses linearity and independence of the last question. The transverse means, written as complex numbers on $e,f$, are $sz/3$ and $sz^2/9$ with $s=2/\sqrt5$. For a turning hand the real part should go from 0.14907 to **−0.02761**. Passing the first result through a fresh ordinary Janus reset instead predicts **+0.04969**. The second imaginary component is the same in these two explanations. The first transverse component is therefore essential.

## 2b · Who can verify this?

The returning author makes its forecast from the two first answers. The sender of $v$ sees the prefix with the reply. Its verification can hide $r$ but it learns $p$ on that receipt. The two collectors compare copies after settlement. For each of 9,216 releases the books at home 0 and the highest home agreed, and a separate Python settlement matched the digest and all signed pages. The [reader](returns.py) selects disjoint pairs by the chart before seeing the replies. Across a panel the scored words use disjoint opening and question streams. Other contacts receive copies without affecting either return. The bounds assume ideal independent preparations.

Both sets of means use the same oblique input cut. The first component is measured along the first axis oriented toward the input. Widths cover all 36 means simultaneously at 95 percent and include rounding.

| Homes | Hand | Pairs | First axis at other neighbour | $e$ there | $f$ there | First axis on return | $e$ back | $f$ back | Width |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1 | 5974 | 0.15158 | 0.16112 | 0.21152 | 0.04388 | -0.03743 | 0.07525 | 0.04935 |
| 20 | -1 | 5922 | 0.13926 | 0.16027 | -0.22070 | 0.04807 | -0.02278 | -0.07469 | 0.04957 |
| 20 | 0 | 5966 | 0.15957 | 0.15239 | -0.00003 | 0.06409 | 0.03091 | -0.00023 | 0.04939 |
| 80 | 1 | 40840 | 0.14837 | 0.14728 | 0.22126 | 0.04928 | -0.02747 | 0.07188 | 0.01888 |
| 80 | -1 | 41091 | 0.14807 | 0.14963 | -0.21963 | 0.04794 | -0.03042 | -0.07980 | 0.01882 |
| 80 | 0 | 40856 | 0.15041 | 0.15105 | -0.00232 | 0.05217 | 0.02326 | 0.00428 | 0.01888 |

All 36 predictions fit. The pure relay misses the real component on both turning hands at both sizes. On 80 homes it also misses the fair service. The fair case on 20 leaves it possible. The turning returns on both sizes exclude zero imaginary component. For the independent transfer check estimate $z/3$ from the first transverse measurement on the smaller chart. Square its confidence rectangle as in the [reader](returns.py) and multiply by $s$. All six second transverse means on 80 homes lie inside the respective rectangles. The two turning rectangles include both signs of the real component. Only the exact rule forecasts the reversal sharply enough here.

## How many operations are visible?

This follow-up uses the simultaneous bounds already given. Consider arbitrary mixtures of finite sequences at fixed $p$. Each action consists of the same turn, its opposite, a fair step or a plain reset, followed by a fresh uniform measurement. Allow idle waits of any length. Choose the sequence independently of the intermediate settings and outcomes. In coordinates oriented toward the tested hand, write the final transverse means as $X,Y$. For a sequence of length $n$ they form $s$ times the product of the selected complex multipliers divided by $3^n$.

The [separating comparison](counts.py) is $0.8Y-X$. Two steps of the chosen hand give 0.085378. Among all other words of length zero through three the maximum is 0.028460 rounded up, attained by adding a plain measurement to those two steps. At lengths four and above the absolute score cannot exceed $s\sqrt{1+0.8^2}/81$. Thus exact agreement forces two steps in the tested hand within this family. For a finite score $w$ with component width $d$, the weight on that word must be at least
$$
 \max(0,(w-1.8d-w_{\rm other})/(w_{\rm two}-w_{\rm other})).
$$
The two 80-home samples give lower bounds 0.396 and 0.561 respectively. Both small samples allow zero.

A single channel outside this family can reproduce the endpoints exactly. It applies $T^2/3$ before the last question. A [further comparison](SETTINGS.md) reveals the intermediate setting while hiding its answer. Even a conclusive operation count would leave idle time unrestricted. This is the limit on interpreting these returns as durations.

## Replay

Set KERNEL as in the [first experiment](RESULTS.md#replay). The rows store separate intermediate and final [histograms](RESULTS.md#replay) relative to the same inputs. Both include the unused aligned cases. Digests cover the complete Collider output lines as before.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals
d=model/candidate_laws/janus_normals
python -B -m "$m.returns" "$KERNEL" | diff "$d/returns.jsonl" -
python -B -m "$m.returns"
python -B -m "$m.counts"
python -B -m pytest -q "$d"
~~~
