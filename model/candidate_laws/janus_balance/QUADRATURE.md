# Can an observer detect a reversed hand?

**Yes, with a second question.** Reversing just B leaves the entire original distribution of public records unchanged. On the new question, after one shared advance the B score with port 4 changed from **+.741 to −.731**. A stayed compatible. Using both questions also limits how often a *common* elapsed parameter on a specified interval could be wrong by half a step.

[Plan](QUADRATURE_PLAN.md) · [Service](odds.py) · [Delivered readings](quadrature.json) · [Bounds](quadrature.py) · [Independent replay](odds_replay.py) · [Tests](test_quadrature.py)

This is the experimental Janus Balance instrument. Janus is the reference candidate and the final law is unknown. The test addresses OPH-04 and OPH-09. Both remain partial.

## 1 · What the original instrument loses

Keep the [agreement clock](ODDS.md), including the matching, the signed reset ports and the trigger. Let $q$ denote the unit direction of the reset question (0 on A, 5 on B). Write $n$ for the unit axis of the hand before applying the recorded sense $d=-w_1$, $z=(q\cdot n)^2$, $L$ for its log gap and $k$ for the number of advances so far. The previous answer of this hand was $w$. Its input is now $wq$. The next answer $w'$ obeys

$$
\mathbb E[ww'\mid\text{prefix}]=q\cdot R_n(dkL)q=z+(1-z)\cos(kL).
$$

This holds from the first moving question onwards. Reversing B leaves this binary distribution unchanged. The switch orientation makes the mask fair independently of the answer, and the choice of neighbour is independent. All other public fields are determined by these, the common request and the reset label. The first six replies are unchanged. Identical conditional laws therefore give identical joint laws by induction, including every later trigger, comparison and copy. This statement concerns public records under independent tickets. The same seed need not give the same book.

## 2a · A question sensitive to direction

For the last two replies only, rotate the question $p=(q\times n)/\sqrt{1-z}$ in place of $q$. Keep the original outlet labels. The rotation still runs about $n$ and the private input is still $wq$. Since $n\times(q\times n)=q-(q\cdot n)n$, the score now has mean

$$
\mathbb E[dww'\mid\text{prefix}]=d\,q\cdot R_n(dkL)p=\sqrt{1-z}\sin(kL).
$$

Reversing B changes the sign on B only. The direction is relative to the port orientation and the prepared sense. Reversing the orientation convention as well could hide the change. These measurements do not pick an absolute orientation of space.

## 2b · What the neighbours can distinguish

On 80 homes observers 0 and 8 are one pair. Use all 40 disjoint pairs. Each partner receives the other's replies, compares masks and recovers the same three decisions to advance or hold. Read the other home's opening mask (positive for 7 and negative for 4), its $d$ and the products $w_8w_{10}$ and $w_9w_{11}$ from those copies. Observers 0 and 79 agree on all openings. Repeat the old 256 releases to split A by preparation. Use 256 new releases with both transverse questions and 128 with B reversed throughout the moving questions.

| B preparation | Hand | Transverse score at one advance | With B reversed | Comparisons in each arm |
| --- | --- | ---: | ---: | ---: |
| 7 | A | +.573 | +.565 | 3,818 and 1,948 |
| 7 | B | +.340 | −.377 | 3,818 and 1,948 |
| 4 | A | +.565 | +.593 | 3,850 and 1,952 |
| 4 | B | +.741 | −.731 | 3,850 and 1,952 |

Use simultaneous 95 percent radii $\sqrt{2\log(1920)/N}$ on the 48 means (two hands, two preparations, four counts, three settings). At count one the radii are below .063 and .089 in the two displayed arms. The A intervals overlap, and both B comparisons separate with the predicted signs. All 48 intervals contain the predicted means.

As in the [original experiment](ODDS.md), condition on the grouping masks. Each fresh orientation hides the selected side. The product removes the preceding sign. Within one mean the service uses independent tickets and the same conditional sign law. No independence between means is required. Applying the same confidence statement to a rival requires independent trials within each group with fixed sign probabilities or an equivalent concentration guarantee. A shared disturbance across a whole release could violate that requirement. The seed blocks specify deterministic replays.

## Which differences in elapsed parameter survive?

Consider an alternative in which both hands use one real elapsed parameter $T$ at fixed preparation and count $k$. Require the same distribution in the direct and transverse runs, with the calibrated signs, offsets and log rates unchanged. The following comparison uses the original and new ordinary settings only. Remove the known projection for each hand $i$ to obtain

$$
C_i=\frac{\mathbb E[ww']_{\rm direct}-z_i}{1-z_i},\qquad
S_i=\frac{\mathbb E[dww']_{\rm transverse}}{\sqrt{1-z_i}}.
$$

These are the mean cosine and sine of $L_i T$ under the alternative. The sum

$$
D=\sum_{i=A,B}\big[1-C_i\cos(kL_i)-S_i\sin(kL_i)\big]
  =\mathbb E\big[2-\cos(a(T-k))-\cos(b(T-k))\big]
$$

uses $a=L_A$ and $b=L_B$. Both terms are nonnegative. At the exact predicted means both vanish. The [irrational ratio](ODDS.md#1--what-the-executable-rule-does) and bounded integrands give the hypotheses of [common_random_time](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63), hence $T=k$ almost surely, even without bounded support. This implication concerns the exact probabilities. The finite books do not establish zero mean defect.

For noisy readings assume $0\le T\le3$. On $1/2\le x\le\max(k,3-k)$ take a lower bound on $2-\cos(ax)-\cos(bx)$. Divide the upper bound on $D$ by that lower bound and cap at one. This bounds $\Pr(|T-k|\ge1/2)$. The calculation covers the interval with closed subintervals of width $1/1024$ using ball arithmetic. For 7 the lower bound exceeds .941 at the two interior counts but only .091 at the endpoints. Near $x=2.37$ both phases nearly return. For 4 the lower bound exceeds .977 throughout.

| Preparation and upper bound | Zero | One | Two | Three |
| --- | ---: | ---: | ---: | ---: |
| 7, planned | 1 | .216 | .173 | 1 |
| 4, planned | .317 | .164 | .250 | .282 |
| 7, refined | .387 | .164 | .103 | .431 |
| 4, refined | .034 | .111 | .210 | .174 |

Both reserved comparisons with 4 pass the planned half-step test. The two planned bounds of 1 give no information. All upper limits are rounded up.

## A stronger bound from the same books

This refinement came after the readings. It uses no new trials. For each of the same 48 sign means, write $r$ for the observed positive fraction. Retain every positive probability $p$ satisfying

$$
N\left[r\log(r/p)+(1-r)\log((1-r)/(1-p))\right]\le \log(1920)
$$

with the endpoint limits. Applying the exponential moment bound to the sum of independent Bernoulli signs and minimizing over its exponent gives a tail bound of $1/1920$ on each side. The union bound over 96 tails gives the same simultaneous coverage. The left side divided by $N$ has its minimum at $r=p$ and second derivative $1/[r(1-r)]\ge4$ in $r$. Thus this region also implies the original radii for $2p-1$. The numerical bisection keeps the outer endpoints. Both sets of conclusions hold on the same confidence event.

For the two uninformative endpoints with 7, $b>a$ and the lag is one-sided. Write $x=|T-k|$. Add an odd term to the defect to separate the near returns.

$$
H(x)=2-\cos(ax)-\cos(bx)+2[\sin(bx)-(b/a)\sin(ax)].
$$

At zero use $x=T-k$ and at three use $x=k-T$. Consequently the extra expectation is available by sine subtraction on the same four means. The coefficients cancel the first derivative at zero. For $0\le x\le1/2$, the cosine Taylor bound and $\sin y/y=\int_0^1\cos(uy)\,du$ give

$$
H(x)\ge x^2\left[\frac{a^2+b^2}{2}-\frac{a^4+b^4}{96}
-\frac{2b(b^2-a^2)}{12}\right]\ge0.
$$

Indeed $\cos(ubx)-\cos(uax)\ge-u^2(b^2-a^2)x^2/2$ by integrating $-\sin v\ge-v$. The [interval calculation](quadrature.py) checks the bracket and covers $[1/2,3]$ where $H$ exceeds 1.350. This yields the refined endpoint limits. Using this one-sided argument in the interior would be invalid.

**Scope.** Without a support bound, finite accuracy leaves arbitrarily late near returns. Take multiples of $2\pi/a$ and use the pigeonhole principle on the fractional parts of multiples of $b/a$. Without a common time law, even exact agreement fixes each hand only up to its own periods on the allowed support. The test constrains the stated family of readings. The shared trigger is still supplied. Stretching a wait without changing any delivery leaves the records untouched. Independent proper time, a clock for the field, gravitational clock shifts and particle masses remain open.

## Replay

The [plan](QUADRATURE_PLAN.md) gives the seed blocks and orders. Each group in the [receipt](quadrature.json) lists A then B, counts zero through three and negative then positive totals. Each digest covers the concatenated book digests in seed order on the [same 80-home atlas](odds_held.json). The direct digest reproduces the earlier one. At the first transverse seed the first ten replies agree with the original instrument. Every release checks the Cartesian calculation and all deliveries. The first of each seed block also checks all three service orders.

~~~sh
python -B -m model.candidate_laws.janus_balance.quadrature
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_quadrature.py
~~~
