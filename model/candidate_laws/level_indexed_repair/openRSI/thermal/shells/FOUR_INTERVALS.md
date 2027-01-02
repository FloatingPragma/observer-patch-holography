# Four intervals distinguish two clock calibrations

**2a and 2b · OW-26 and OW-27.** Observer 4720 measures one interval P from credit 332 to 333 on each of four releases. Call these durations $P_h$ in one stable unit. Compare

$$
 L=425P_{3142}+448P_{4949},\qquad
 R=179P_{3697}+791P_{4728}.
$$

* **A common radial shape up to any fixed gain gives $L>R$.**
* **Any independent profile at 4720 through thirteen contacts gives $L<R$.**

Both predictions survive relative errors strictly below **1/2000** on each reading. Four is the minimum number of **P readings even with adaptive choices** on the 19 releases with identical inputs at both receivers. Even three perfect readings can agree exactly between these accounts.

[Exact reader](relay_pair.py) · [Counterexamples for all triples](three_intervals.json) · [Payment records](relay_pair.json.gz) · [Clock family](RELATIVE_GAIN.md)

## What is held fixed

Use the [520 single releases](COMMON_RATES.md) after joint clearance of 8,192 each at 732 and 2124 on bounded Level 202, opening 1477, placement zero, stock one. Use A = 5170 and B = 4720. The [19 matched releases](RELAY_PAIR.md#why-one-extra-worker-cannot-do-it) give A and B the same entire signed posting histories and arriving packets, even before discard. Identifying each prepared release is a laboratory input. Measure P on undisturbed copies. The [paid return](PAID_RETURN.md) changes the route.

At each station use a fixed nonzero nonnegative linear combination of cumulative ball counts $N_i$ of receipts through contact distance $i$. Require all 520 strict order comparisons under affine translation with a fresh offset per release. In the first account both stations use the same weights, times a constant $r>0$ at A. In the second, B chooses its weights independently but stops by radius thirteen. The second sign uses no restriction on A. A common shape first becomes possible at [radius fourteen](RELATIVE_GAIN.md#exactly-fourteen-contacts-are-needed-for-a-common-shape). Separate longer profiles remain possible.

An unknown positive conversion factor shared across releases cancels. A fresh conversion per release would destroy the test. Substituting B's credit count for P gives $L=873$ and $R=970$ automatically. That count has no sensitivity to the intervening payments.

## Why the signs are forced

Put $S=L-R$ and $T=L+R$. On every single ball through radius thirteen the reader verifies $2000S+T\le0$. This extends to nonnegative mixtures. For a common shape use four strictly positive [differences of ordered readings](RELATIVE_GAIN.md#two-releases-constrain-a-third) in the notation of that comparison.

$$
 E=L(4716,3,4,3,5),\quad I=L(5636,6,1,6,2),\quad
 J=L(5166,7,2,7,3),\quad K=L(5397,1,2,1,3).
$$

These four calibration releases are distinct from the test releases. The inequalities hold coefficient by coefficient on all 101 ball radii.

| Gain | Lower bound for $2000S-T$ |
|---|---|
| $0<r\le28/25$ | $200(714E+163J+103K)$ |
| $r\ge28/25$ | $200(717E+1568I+207J)$ |

The reader checks both endpoints of the first interval, then the left endpoint and slope on the second. All expressions are affine in the gain. Hence $2000S>T$ for every common fit. Perturbing every duration by relative error at most $e$ changes S by at most $eT$.

## Why three cannot suffice

For each of the $\binom{19}{3}=969$ fixed triples there is a common calibration and a separate calibration through thirteen with **identical P on the triple**. Both fit all 520 orders. Both also satisfy the [strong inequalities](RELAY_PAIR.md) on all 43 releases reaching credit 335 at B. Those additional predictions cannot select between the two.

Each of the 202 rows in the [certificate](three_intervals.json) gives three sparse maps of radius to integer coefficient, $(w,a,b)$. Compare $(28w,25w)$ at A and B against $(a,b)$ there. The reader verifies the strict offset windows and the 43 bounds on each fit, forms the set of releases with equal P and checks the union of all triples contained in those sets. A different pair may witness each triple. The first 34 rows already cover them. Optimization on this panel supplied examples. Integer and rational checks suffice for the proof.

## Let the readings decide which release to measure next

The same minimum holds for a deterministic strategy choosing successive releases after seeing earlier P values. Restrict the common account to the single gain $28/25$. Both families are then closed under positive rescaling and convex mixing, including the strict offset conditions and both bounds on the 43. For each release the two gaps are linear functions of its weights. The ratio bounds are linear inequalities after multiplying by the positive denominator.

1. Whatever the first choice x, use units giving $P_x=1$. The overall scale is free. Let y be the second choice on that answer.
2. For each possible third choice z, keep all certificate pairs tying on x, y and z. Normalize both accounts of each pair by their common $P_x$. Form the interval from the smallest to the largest resulting $P_y$. Every value in it is possible by using the same convex coefficients on the two normalized pairs at the ends. They will still tie on z.
3. For every x and y these 17 intervals have a common positive point. The reader checks all 171 unordered pairs by exact rational comparison. Swapping x and y reciprocates the intervals and preserves a common point. Return a common value as the second answer. Whichever z the strategy now chooses, some two fixed calibrations give exactly that transcript through the third answer.

Repeating a choice or stopping earlier provides no advantage. Thus no deterministic three-reading decision can always succeed, even with exact observations and the 43 bounds. The proof asks only for indistinguishable alternatives along one branch of each strategy. It leaves other intervals, independent gain measurements and added instruments open.

## A sector measurement with no count of turns

For a conditional implementation require the [free three-level clock](MISSED_TURNS.md) with the same energies across releases, certain sector stops and independent strength control leaving durations fixed. Start in the sector at 332 and read whether it returns at 333. On each repetition hold one independent exponentially distributed strength during the gap, with common mean $s>0$. Let $F_h$ be the probability of **leaving** that sector. With $\omega_i$ the three positive pairwise angular frequencies, put $c=2/9$, $x_i=s\omega_i P_h$ and $K_s=s\sqrt{c\sum_i\omega_i^2}$. The equal energy populations and the exponential average give

$$
 F_h=c\sum_i\frac{x_i^2}{1+x_i^2},\qquad
 \sqrt{F_h}\le K_sP_h\le\sqrt{\frac{F_h}{1-F_h/c}}\quad(F_h<c).
$$

Indeed every single fraction is at most $F_h/c$, so each factor $1/(1+x_i^2)$ is at least $1-F_h/c$. The unknown positive $K_s$ is common to all four. For $F_h\le1/5000$, using $\sqrt{F_h}$ in place of $K_sP_h$ has relative error below $1/2000$ since $\sqrt{1-9/10000}>1999/2000$. A sufficiently small common mean exists for fixed finite frequencies and durations.

For estimates with simultaneous intervals $[l_h,u_h]$ and $u_h<c$, propagate $[\sqrt{l_h},\sqrt{u_h/(1-u_h/c)}]$ into both sums. Require disjoint ranges to decide the sign. Small probabilities may require many trials. No frequencies, independent exposure standard or randomized strength control have been measured here. The physical choice of clock and its relation to gravitational response remain open.

Run **python3 -IBS relay_pair.py** for the matched preparations, the signs, the error bound and all triples.
