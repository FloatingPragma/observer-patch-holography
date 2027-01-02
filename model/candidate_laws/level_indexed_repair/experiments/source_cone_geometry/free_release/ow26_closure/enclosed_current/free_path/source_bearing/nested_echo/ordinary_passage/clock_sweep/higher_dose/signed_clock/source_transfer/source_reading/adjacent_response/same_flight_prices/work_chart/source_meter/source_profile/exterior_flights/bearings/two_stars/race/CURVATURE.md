# Can 7 and 18 each choose a different optical clock?

**2b · Level 202, seed 1477 · OPH-09, OW-26 and OW-27.** On each of three preparations the records require the relative rate to change direction at least three times. No pair of [single interval clocks](THIRD.md#why-four-changes-are-decisive) can do that if each reader assigns fixed increments to its six kinds of payment. Even independent endpoints, rates, origins and prices on every preparation fail. The ticket order itself is consistent.

[Exact replay](curvature.py) · [New releases through pair 296](curvature.json.gz) · [Last six pairs](memory_tail.json.gz) · [Native replay](curvature_native.py) · [Prices with memory](MEMORY.md)

## What the observers compare

Use [the same preparations and full earlier books](FULL_CLOCK.md) of level-indexed repair v0.1. Continue admitting one unit at 7 then one at 20, settling after each. Count those purchases in pairs to index the experiment. Neither observer uses purchase count as a clock. Each dates receipts on its own book. Each issue and receipt contributes a constant nonnegative increment, specific to its gateway and direction. There is no extra charge for admissions. The six counts use gateways 0, 1 and 7 for receipts then issues.

Let $x_i$ be the index at receipt $i$ of 7 and $y_j$ the index at receipt $j$ of 18. Write $X_i=X(x_i)$ and $Y_j=Y(y_j)$ for their proposed dates on one comparison scale. Every directed chain of tickets requires strict increase. The reader matches issues to receipts by ordinal on each directed link and retains local order. The order of unrelated purchases supplies no comparison.

## Four groups of comparisons

Each entry $i/j$ refers to these two receipts. The direction column gives the outer two arrows at positions 1 and 4. Reverse both arrows at positions 2 and 3. Use rows A for openings $(3,3,0,0,0)$ and $(4,0,1,0,1)$ and B for $(4,1,1,0,0)$. Each calculation uses just one opening.

| Group | Outer order | 1 | 2 | 3 | 4 | Pairs |
|---|---|---|---|---|---|---|
| 1 A | $Y\to X$ | 229/206 | 242/221 | 292/278 | 305/293 | 60,66,88,93 |
| 1 B | $Y\to X$ | 310/299 | 320/311 | 370/368 | 380/380 | 94,99,118,123 |
| 2 | $X\to Y$ | 382/383 | 401/405 | 409/413 | 428/435 | 124,131,133,140 |
| 3 | $Y\to X$ | 593/624 | 595/626 | 632/669 | 634/671 | 204,204,219,219 |
| 4 A | $X\to Y$ | 704/753 | 772/831 | 775/834 | 843/912 | 245,270,270,296 |
| 4 B | $X\to Y$ | 753/809 | 775/834 | 821/887 | 843/912 | 263,270,287,296 |

On each book within each row, the **six counts from position 1 to 2 equal those from 3 to 4**. In group 3 both spans at 7 add $(0,1,1,0,1,1)$, and both at 18 add $(1,0,1,1,0,1)$. Thus the two increments agree on each book whatever prices that observer chooses.

Calculations from the openings selected the groups before the native extension. The first 64 pairs on A and 80 on B were already recorded. This includes the first comparison of 1 A. The two native traversals agreed on all 1,360 further releases through pair 296. The replay checks both the routes predicted from the openings and the full directed order recovered from the signed records.

## Why the relative rate has to turn

Use $h=X^{-1}\circ Y$. The arrows $X_{228}\to Y_{206}$ on A or $X_{309}\to Y_{299}$ on B at the start and $Y_{913}\to X_{844}$ at the end put the entire span inside the image of the increasing continuous $X$. For the first two groups the upper comparison $Y_{436}\to X_{429}$ is already available at pair 142. Group 3 itself ends with $Y_{671}\to X_{634}$.

Write the four $y$ readings as $a\le b\le c\le d$. Then $b-a=d-c$. In groups 1 and 3 the outside comparisons give $h(y)<x$ and the inside ones give $x<h(y)$. Equal sums of the two outer and two inner $x$ readings imply
$$
h(a)+h(d)<h(b)+h(c).
$$
So $h(b)-h(a)>h(d)-h(c)$. In groups 2 and 4 the inequality reverses. In particular the common width is positive. For a smooth conversion the mean value theorem applied first to $h$ and then to $h'$ forces a point of negative second derivative in the first group, positive in the second, negative in the third and positive in the fourth. The four interiors are disjoint in $y$.

Suppose $X'=P(X)$ and $Y'=Q(Y)$ with fixed polynomials of degree at most two, positive on their respective ranges. Then
$$
h'(y)=\frac{Q(Y(y))}{P(Y(y))},\qquad
h''(y)=Q(Y(y))\frac{(Q'P-QP')(Y(y))}{P(Y(y))^2}.
$$
The cubic terms cancel. A polynomial of degree at most two cannot change sign three times. The zero polynomial also fails. This proves the exclusion separately on every preparation.

Two earlier bounds follow.

* **Pair 142.** When both rates are affine or constant, $Q'P-QP'$ is constant. The first two groups already disagree. This covers two independent past half-lines, even with different upper endpoints.
* **Pair 219.** When either rate is affine or has a real root, three groups suffice. Take that rate as the denominator, since reciprocation reverses the derivative sign throughout the common range. For an affine denominator the second derivative of the ratio has constant weak sign, as multiplication by the cubed denominator gives a constant. For a quadratic denominator with root $r$ put $u=1/(z-r)$ and multiply numerator and denominator by $u^2$. This monotone change of coordinate on the common range leaves an affine denominator. The derivative can change sign at most once. This covers bounded modular intervals as well.

These are sufficient lengths. A shorter retrospective test from the observer-time team excludes the quadratic class by **pair 270** on all three openings. The earliest such exclusion remains open.

| Group | Outer order | 1 | 2 | 3 | 4 | Last pair |
|---|---|---|---|---|---|---:|
| 1 A | X before Y | 174/143 | 195/168 | 310/299 | 331/324 | 103 |
| 1 B | X before Y | 153/119 | 195/168 | 292/278 | 334/327 | 105 |
| 2 | Y before X | 401/405 | 410/416 | 434/441 | 443/452 | 147 |
| 3 | X before Y | 456/468 | 458/470 | 593/624 | 595/626 | 204 |
| 4 | Y before X | 610/644 | 632/669 | 753/809 | 775/834 | 270 |

The first and last arrows enclose the full span in the image of X. The [shorter check](peer/short.py) uses local order as well as the latest reported arrows. On B, receipts 335 and 411 of 7 already precede receipts 327 and 416 of 18. This covers the required earlier 334 and 410. The paired increments still match and all four signs reverse together.

The argument also works for other increasing local indices whenever the paired increments agree. A different rate law or an increment that remembers earlier payments could break a premise. [One more payment in memory](MEMORY.md) gives an exact test on the same histories. No elapsed duration, acceleration or gravitational strength follows here.

Run `python3 -IBS curvature.py` here. In the simulator environment run `python3 -IB curvature_native.py` for both service orders.
