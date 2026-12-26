# Can four observers predict what the rest will measure?

**Four suffice on the 80-home chart. Three cannot guarantee it.** Two disjoint groups of four each recovered the same changing pattern of questions in one unforced settlement at a time. At 48 other homes they predicted the distribution of a later turn. In 96 new runs the mean scores were 0.245 and 0.062 against predictions of 0.250 and 0.0625.

This is a contact variant of [Janus Interval](../README.md). Janus remains the reference and the final law is open. The bound concerns exact recovery of the initial question types for every opening from changes of sign products. It allows each observer its own words and the words received directly. The reader knows the chart. The result gives no dimension, independent tick duration, gravity or particle identification.

[Rule](rule.py) · [Derivation from two active probes](ACTIVE.md) · [Single-release plan](ORDINARY_PLAN.md) · [Angle plan](ANGULAR_PLAN.md) · [Tests](test_passive.py)

## 1 · What is carried through a contact?

At home $i$ let $z_{i,t}$ equal one when the product of the three first signs is negative. Position zero is the first word of the author. All earlier positions repeat the opening for the recurrence. Over the binary field write $\delta$ for taking endpoint differences, $\partial$ for summing incident values, $L=\partial\delta$, and $d_t=\delta z_t$. Thus $L$ adds the home and its three neighbours. Components multiply separately.

Use the current disagreement at every contact. Reverse that decision if the previous three disagreements alternated twice. Consequently a contact can act even on agreement. This changes the counting requirement in the [delivery bound](../clearance/README.md). Both ends evaluate the same comparison on earlier words. They need only the last bit and the number of consecutive changes capped at two. The [ordinary selection of questions](../law.py) still uses $Lz_t$. The correction affects the next products through pole orientation. All dependencies remain on earlier words as in [Interval](../README.md#1--what-the-homes-do). The choice of settings and the product channel are designed.

$$
z_{t+1}=z_{t-1}+Lz_t+
 \partial\big[(d_{t-1}+d_{t-2})(d_{t-2}+d_{t-3})\big].
$$

The opening $x$ enters the equation for $y_t=z_t+x$ only through $k=Lx$. In fact $y_t=0$ through position zero, $y_1=k$, and the right side for $y$ has the same form plus $k$. The choice at position $t+1$ is $k+Ly_t$. A pulse adds a further known bit at its intervention. Any opening shift in the kernel of $L$ leaves the entire relative product history and every question type unchanged. At matched draws even the signed angular histories agree. This ties the experiment to recoverable quantities. The rule has not identified the absolute signs from these readings.

## 2a · Recover one more author

Suppose a reader knows $y$ at a home and two neighbours up to position $m$. It can recover the third neighbour through $m-1$. Start that missing series at zero. At each position $t$ from one through $m-1$, the equation for the middle home uses its known $y_{t+1}$ and $k_i=y_{i,1}$. The unknown neighbour enters once at $t$. All its other terms use earlier positions, already recovered. Solve for that bit and continue. This works even if the other two neighbours carry large signals. The [reader](passive.py) checks for conflicting extensions.

At each stage extend simultaneously wherever two neighbours and the middle home are known. With the [listed groups](ORDINARY_PLAN.md) all authors are reached within four stages on twenty homes and eight on eighty. This leaves at least the first difference at every author. It gives the entire initial $k$ and therefore every subsequent relative product and response choice by forward evaluation. No passive release needs a prescribed opening or a pulse. Only the comparison of ordered positions in delivered histories enters this argument.

### Why fewer cannot guarantee recovery

On these charts $\ker L$ has dimension 6 and 12 respectively and lies in $\operatorname{im} L$, by the [binary calculation](../test_stationary.py). For any $k$ in this kernel choose an opening with $Lx=k$. The unforced products cycle through $x,x+k,x+k,x$. No contact alternates twice in succession. Thus the correction vanishes and this cycle is an exact solution through settlement.

In this family a visible author gives at most one bit about $k$, even over its entire relative history. At a home and its three neighbours the four bits sum to zero. A home reading those reports therefore gives at most three independent bits. Even pooling all the permitted histories, fewer than two homes on twenty or four on eighty leaves a nonzero $k$ invisible against zero. With only the readers' own histories the lower bounds are six and twelve. Each bound is attained by two separate groups. This counts observers with the stated interface. More channels or a restricted launch menu could change the minimum.

Remove 18 from the first smaller group and 74 from the first larger one. The [two matched controls](ordinary.json) for each size give identical allowed histories at all remaining readers. Yet the opening profiles differ by 0xb6c8 and 0xa5006f9000c0c0f9ff9 respectively. Even a decoder unrelated to the extension above must fail on one of the alternatives.

## 2b · Predictions from separate groups

The [ordinary reader](ordinary.py) used sixteen openings on each chart. At twenty homes it used author positions zero through five. At eighty it used zero through nine. Each side recovered the same profile from scratch. In the direct comparison on eighty homes the observers were {20, 37, 62, 74} and {42, 46, 48, 64}. Their sixteen visible authors apiece were disjoint. The inputs exclude all other copies, the random draws and the identity of the opening.

| Homes | Positions checked | Wrong relative products | Wrong choices | Wrong choices dropping the correction |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 1,600 | 0 | 0 | 166 |
| 80 | 14,080 | 0 | 0 | 4,512 |

These are mostly reconstructions. On eighty homes 2,560 positions lie beyond the input author histories. A direct report at nine reaches its reader at ten. The 768 final choices at eleven outside both groups are beyond even that receipt. The predictions are calculated separately from the specified records after settlement. An exchange to assemble a group during a run is not part of the law.

## What about the actual directions?

On [96 further releases](angular.json) score only the final turn at the 48 authors outside both direct groups. The [scorer](angular.py) uses the dot product of the signed directions at positions ten and eleven. The [endpoint calculation](../DERIVATION.md) predicts its mean. For each competing rule keep only disagreements with the forecast, subtract 5/32 from the score and reverse the difference for a long forecast. The two predicted means on these disagreements are then $+3/32$ and $-3/32$.

| Reading | Words | Predicted | Measured mean and simultaneous radius |
| --- | ---: | ---: | ---: |
| Short | 2,316 | 0.25000 | 0.24491 ± 0.06620 |
| Long | 2,292 | 0.06250 | 0.06169 ± 0.06655 |
| Against keeping the first setting | 2,342 | 0.09375 | 0.09569 ± 0.06583 |
| Against immediate contacts | 2,289 | 0.09375 | 0.07667 ± 0.06659 |

The measured intervals exclude both rival means on the respective disagreements. Conditional on the opening, all choices and comparison sets are fixed by the products. At every incoming direction the same mean applies. For independent ideal fresh draws the width-two scores give the simultaneous 95% radii $\sqrt{2\log(160)/n}$ by Hoeffding and a union bound. The two groups share the outcomes and the comparisons overlap. Count each author once within a comparison. Deterministic seeds are for reproducibility.

The alternatives receive the same inferred starting pattern. The comparison tests their forecasts on records generated by this particular rule. It cannot pick the law of our universe. A different physical clock, a different source assignment and a description entirely in terms of local contact memory remain possible.

A [test of the intermediate turn](RESOLUTION.md) shows why the endpoint agreement alone can mislead. A finite jump process with constant rates and passive readings cannot produce both turns. A resettable instrument reproduces them with an extra binary condition for each direction.

## Replay

Use the [pinned environment and Collider](../README.md#replay) from the root. The [separate replay](../collider.mjs) recognizes 010 and 101 in a three-bit register and checks the authored streams by batch. Python checks the deliveries and agreements. The JSON files also retain digests of the full journals.

~~~sh
python -B -m model.candidate_laws.janus_interval.tail.trial
python -B -m model.candidate_laws.janus_interval.tail.changing
python -B -m model.candidate_laws.janus_interval.tail.ordinary
python -B -m model.candidate_laws.janus_interval.tail.angular
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/tail
node model/candidate_laws/janus_interval/collider.mjs "$LDC/docs/kernel"
~~~
