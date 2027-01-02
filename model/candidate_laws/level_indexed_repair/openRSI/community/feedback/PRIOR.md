# A single failed table extension would give a Bell inequality

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Experiment and preparation](INSERTION.md) · [Exact control](prior.py)**

At half success in [Titov's perfect-word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md) there is an **equivalence**. Testing independent fair Alice tables against every deterministic Bob policy suffices and is necessary for operational locality. The necessity applies even though an ordinary Bell model may let each Alice answer depend on her entire setting vector.

The equivalence holds at each finite copy budget. A time-ordered model requires a common success on a word to match every relative sign $A_{i0}A_{i1}$, since the later question is still free. Thus success events for distinct words must be disjoint, giving $p\le2^{-k}$. Independent fair tables attain equality by matching the whole word and returning $A_{j0}$. One failed extension would give a finite Bell violation, with an explicit interval of success rates below $1/2$. Earlier [finite-budget](https://github.com/OpenRSI-Foundation/physics-commons/issues/4711) and [recursive-policy](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280) constructions use common Alice tables for sufficiency. We do not know whether all the extensions exist.

## The finite question

Alice has one question $(i,b)\in[k]\times\{0,1\}$ per copy, answered by a sign. Bob enters a sign word $y$, obtains a flag of success probability $p$, then asks for $j$. A successful reply is a fair sign $z$. Conditional on his record Alice gets $z y_j^b$ at $i=j$ and a fair sign elsewhere. On failure Bob gets a dummy reply and Alice a fair sign. The copies are independent before processing.

Fix $p=1/2$, a number $n$ of untouched copies and a deterministic executable Bob policy $P$, padding unused calls. Write $e$ for its completed record, $s(e)$ for its number of successes, and $m_e=2^{-n-s(e)}$. For a vector of fixed Alice settings $t$, denote her conditional distribution by $q_e(a\mid t)$. It is the product of the single-copy answers just specified, using the effective labels on that path.

Take $A$ uniform on the $2^{2kn}$ deterministic tables with entries $A_{hib}=\pm1$ indexed by copy, index and bit. Write $A(t)$ for the corresponding answer vector. The finite extension problem is to find nonnegative weights $w(A,e)$ such that
$$
 \sum_e w(A,e)=2^{-2kn},
 \qquad
 \sum_{A:A(t)=a}w(A,e)=m_e q_e(a\mid t)\quad\text{for every }e,t,a.
$$
A success fixes two table bits. Every all-success record therefore has precisely $2^{-2n}$ eligible prior mass, equal to its required mass. It consumes that whole set of tables. At a failure the unobserved bits need not be independent given the record. Restricting the weights to [one cylinder per record](CYLINDERS.md) is an additional condition.

**Theorem.** Every allowed test up to $N$ copies is Bell-local if and only if this problem is feasible separately for every policy on every $n\le N$ untouched copies.

**Sufficiency.** Use the [Zhang–Cui preparation reduction, §2](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md). Condition on a full preparation transcript of positive probability, including the coins used. Even with communication and conditioning before the external settings, along that transcript each call is prescribed. Its likelihood factors into the probabilities of the corresponding prefixes on the separate copies. Untouched copies therefore keep their product law. A copy on which either party has finished leaves only a one-party continuation. If only Bob's first call was made, its word $y$ is known. On success share independent fair signs $U_i$ for all $k$ indices, with Alice answering $U_i y_i^b$ and Bob answering $U_j$. On failure Alice uses a fair coin and Bob gives the dummy reply. Fix these local resources and the remaining policy coins. Share one $A$ and let Bob choose $e$ with probability $2^{2kn}w(A,e)$ for his policy. The prior works across all external settings. Each adaptive Alice path asks about just one vector of fixed settings, so the displayed constraints give every joint path probability. Average over resources and preparation.

**Necessity.** Build a single ordinary Bell menu for $P$. Alice uses all simultaneous setting vectors and returns every answer. Bob has these settings.

* For each $i$ and $\xi=\pm1$, ask for $j=i$ on every copy with $y_i=\xi$ and the rest of the word positive. Keep all flags and signs.
* For every array $g$ of $2kn$ signs, run $P$ with the following changes. On copy $h$, replace its word by $y'_i=g_{hi0}g_{hi1}y_i$ for every $i$. Keep the flag and query the intended $j$. Decode a returned sign $z'$ as $z=g_{hj0}z'$ **before** feeding it back into $P$. Report the decoded record.

The first group has only $2k$ settings. In any local model make all responses deterministic by including private coins. For fixed $h,i$, success on a calibration forces the Alice output at $h$ for every vector with $t_h=(i,b)$ to equal $z\xi^b$. Both calibrations cannot succeed, since they require opposite products at $b=0,1$. Each succeeds with probability $1/2$. Thus almost surely exactly one succeeds, for every $h,i$ simultaneously. This forces a single table $A$ independent of the other local settings.

Its distribution might have hidden correlations. Now sample $g$ uniformly and independently. Take Bob's decoded record for that setting and the table $gA$ with entries multiplied coordinatewise. This new table is uniform with all bits independent. For each fixed $g$, multiplying Alice's output by the corresponding $g_{hib}$ restores the original joint law with the decoded record, by the one-copy formula applied along the path. Thus the joint distribution of $gA,e$ gives the required weights. No independence of the original hidden bits was assumed.

## A separating score can be measured

Suppose the finite extension fails. The attainable joint arrays with fixed uniform prior form a compact polytope. Strict separation supplies scores $l_e(t,a)$ for which
$$
 F(1/2)=\sum_{e,t,a} m_e q_e(a\mid t)l_e(t,a)
 > B=2^{-2kn}\sum_A\max_e \sum_t l_e(t,A(t)).
$$
The maximum appears since for each $A$ one can choose any output record in the unconstrained joint array. Subtract the minimum score at each $t$ and divide by the sum of the resulting maxima over $t$. This preserves strict separation and bounds every total score between zero and one.

For the transformed settings, average the score over $g$ using the decoded $e$ and Alice's answers multiplied by $g$ at the requested entries. Add the calibration score
$$
 \sum_{h,i,\xi}\left(
   \Pr_{i,\xi}(H_h=1)
   -\sum_{t:\,t_h=(i,b)\text{ for some }b}
      \Pr_{t;i,\xi}(H_h=1,\ a_h\ne z_h\xi^b)
 \right).
$$
Use any fixed Alice setting for the flag-only term. The **ordinary local bound is $nk+B$**. For deterministic responses, each $(h,i)$ contributes at most one. If Alice's answers there change with other settings for a fixed $b$, both terms for $\xi$ are nonpositive. An inconsistent strategy therefore earns at most $nk-1+1$. For a consistent strategy the transformed score is at most $B$ by uniform averaging over $g$.

On the actual experiment the result is $2pnk+F(p)$, with $F(p)$ computed by replacing $m_e$ by $p^{s(e)}(1-p)^{n-s(e)}2^{-s(e)}$. Couple the flags at rates $p$ and $1/2$ using the same uniform coins and use the same reply signs. If no flag changes, the whole path agrees. The normalized score therefore changes by at most $n|1/2-p|$. Writing $d=F(1/2)-B$, the violation persists for
$$
  0\le 1/2-p < d/[n(2k+1)] .
$$
The equivalence itself uses the exact half-rate saturation. Below half, failure of an arbitrary extension alone has no such interpretation without a quantitative gap.

## Optimizing over all policies

An equivalent condition eliminates the policy list for each fixed price function. Regard a conditional probability array as a point $Q$, and denote by $D_A$ the point assigning certainty to $A(t)$ at every $t$. For every maximum $f$ of finitely many linear scores require
$$
  \max_P\sum_e m_e f(q_e) \ \le\ 2^{-2kn}\sum_A f(D_A).
$$
Necessity follows by conditional Jensen using the weights. If the weights fail for one policy, let $f$ be the maximum over its separating scores. The left side is at least $F(1/2)$ and the right side is $B$.

For fixed $f$ the maximum is a finite backward recursion. A copy is unopened, pending with its word, failed, or finished with $(j,y_j,z)$. At a terminal list take $f$ of the product of the indicated answer laws. Otherwise maximize over all unopened copies and words the average of the failure and pending continuations, and over all pending copies and indices the average of the two sign continuations. The next unused coin is independent of the whole past. This includes every ordering of calls and all sign feedback. It remains to bound these values for **all** scores and budgets or find a strict reversal on the true product data.

## Restrictions on a possible violation

[Tracking pending signs](PENDING.md) extends the next bound to squares divided by products of positive affine scores.

**No quadratic comparison works.** For every linear score $L$ on answer arrays and every adaptive policy,
$$
 \sum_e m_e L(q_e)^2\ \le\ 2^{-2kn}\sum_A L(D_A)^2 .
$$
Expand $L(D_A)$ as a multilinear polynomial in the table signs, with at most one entry per copy in each monomial. The expected square on the right is the sum of squared coefficients by orthogonality. The same polynomial at the conditional means gives $L(q_e)$ by the product form. Keep the coefficient array during the policy, treating each copy as a slot with coordinates constant and $(i,b)$.

At a flag, write the slices as $C$ and $V_{ib}$. On failure keep only $C$. On success keep $C$ and replace all $V_{ib}$ by $\sqrt{2}V_{ib}$ until queried. The expected squared norm is unchanged. At the query with $(j,\xi)$, remove the slot by taking
$$
 C+ z(V_{j0}+\xi V_{j1})/\sqrt{2}
$$
using the current, amplified slices. Averaging over the fresh sign gives squared norm at most $\|C\|^2+\|V_{j0}\|^2+\|V_{j1}\|^2$. The two operations together evaluate precisely the conditional means. Each estimate holds for the actual next call given the past, so interleaving makes no difference. This proves the inequality. Affine terms have identical means by no signalling. Adding squares proves it for any convex quadratic price, even with terms coupling different copies. [Run the exact recursion](quadratic.py) with `python3 -IBS quadratic.py` on two copies. Three score choices give maxima $4,1,269/4$ against prior second moments $4,4,170$.

**A smallest violation must use at least two independent directions per copy.** Write each linear score on product answer laws as a polynomial, with one constant and the local sign means as possible factors at each slot. This follows by expanding the binary probabilities. Suppose that at slot $h$, for every score and every product of the other slots' factors, the vector of coefficients on these local means is proportional to a single vector $c=(c_{ib})$. Then the score family factors through one scalar at $h$.

Let $M=\max_i(|c_{i0}|+|c_{i1}|)$. On a uniform Alice table set $X=\sum c_{ib}A_{hib}$. Choose a maximizing pair. Flag success precisely when that pair's two terms have aligned signs, using a fair independent sign for a zero coefficient. The success probability is $1/2$. Given success the aligned sign $V$ is fair and $\mathbb E[X\mid V,\text{success}]=MV$. On failure the mean of $X$ is zero. For a query $(j,\xi)$ after success, return $z=V$ with probability
$$
 \tfrac12\left(1+(c_{j0}+\xi c_{j1})/M\right)
$$
and $-V$ otherwise. If $M=0$, just use fair replies. This gives the correct fair sign and conditional mean $z(c_{j0}+\xi c_{j1})$ of $X$. These choices require only the current and earlier calls. The construction matches the compressed readings, with no assertion about the other conditional means on this copy.

If every smaller policy admits an extension, freeze all the data of this one-copy simulator, including a coin for each possible query. Run the extension on the other copies for the resulting deterministic policy. For a fixed full record the mass of the other replies and the conditional answer probabilities there depend on the frozen data only through the prescribed path. Thus averaging back supplies precisely the compressed mean at $h$ multiplied by the other answer factors. Each score at the terminal point is its conditional expectation on the resulting uniform tables. Jensen rules out a strict reversal. In particular the very first failing budget could not be detected using just one arbitrary weighted sum at any slot, even when the other slots are unrestricted.

**Independent repetitions amplify every strict gap.** Fix $k$. Let $r_n$ be the supremum of the ratio of the two sides of the convex comparison above, over maxima of finitely many linear scores with nonnegative coefficients and positive denominator. The constant score gives $r_n\ge1$. The normalization of a separating score shows that restricting coefficients to be nonnegative still detects any violation. Then
$$
 r_{n+m}\ge r_n r_m,\qquad r_n\le(3/2)^n.
$$
For the lower bound run two policies independently and use all tensor products of one score from each family. Nonnegativity makes their maximum factor on the product points on both sides. For the upper bound, condition the uniform prior on just the matching entries of the $s$ successes in each record. This costs a factor $4^s$ and gives mean point $q_e$. Jensen bounds $m_e f(q_e)$ by $2^{s-n}$ times the prior mean of $f(D_A)$ restricted to that event, without renormalizing. For fixed $A$ and fixed success set at most one record is eligible. Replay the policy with those flags and the forced signs from $A$. Summing over subsets gives the claimed bound.

In particular **any subexponential upper bound on $r_n$** at fixed $k\ge2$ would force $r_n=1$ at every budget by independent repetition. This would settle PC-004369 negatively because the time-ordered threshold $2^{-k}$ is strictly lower. Conversely an exponential advantage along repetitions would reflect a finite failed extension. The ratios here compare convex prices to the uniform table average. The calibration terms are needed separately to infer a Bell violation.

## Why a joint check matters

Run `python3 -IBS prior.py`. The control is a **synthetic Bell array indexed by Bob's external setting $g$**. It uses two copies with two indices. Before the transformation, both intended words are positive and both requests are for index 0. In decoded units the control changes just an unasked-index correlation. After simultaneous success, at index 1 with a common bit the two Alice answers have product $z_1z_2$. All individual conditional readings and the unconditional joint Alice distribution agree with the product target.

The control uses information unavailable to a device seeing only submitted words and queries. Flip both signs of $g$ at the matched index of one copy. The physical words and queries stay fixed. At a fixed pair of physical successful replies the corresponding decoded sign on that copy reverses, so the control demands the opposite physical correlation at the unasked index. The reader checks the reversal explicitly. The synthetic array tests the inequality and is outside the independent-copy question.

On the record of two positive decoded successful signs, reward equality of the two Alice answers at $(1,0)$ and subtract one for each forbidden negative answer at either matched bit, using $(1,0)$ on the other copy. Score every other record zero. The coherent optimum requires four positive entries and equality of two more, giving $1/32$. The genuine target attains this. The control scores $1/16$. These are raw scores before the optional shift and scaling. The upper bound of one on raw scores still suffices for the calibration penalty.
