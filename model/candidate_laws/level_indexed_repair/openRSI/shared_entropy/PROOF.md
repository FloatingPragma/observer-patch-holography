# Counting the histories at fixed work

**2a and 2b · Level-indexed repair v0.1.** Fix the [four readers, origin and three tables](README.md#what-the-observers-compare). The [checker](count.py) uses integers and fractions. The large counts below concern finite words with enough space to record every entry. The [native tests](README.md#two-controls-on-the-reference-law) use 216 or 432 grants per traversal.

## Three frequencies left free

Write $w_p$ for the fraction of grants on path $p$ including the numbered exit, and $m_p$ for the number of its occurrences among the 216 recurrent opening and buyer pairs. The reference distribution is $q=m/216$. In the matrix of the three tables a column contributes one to its buyer and exit cell and its issue counts to the corresponding worker cells in both other tables. Exact elimination gives rank 48 on 51 paths.

For terminal leaf $C$ let $I$ follow it and $J$ precede it in the cycle $33,7,65$. Use the two collector doors in increasing order. The following table gives the only nonzero entries of $d_C$.

| Issuers | $m$ per door | $d_C$ first | $d_C$ second |
|---|---:|---:|---:|
| $0,C$ | 6 | −1 | 1 |
| $0,J,0,C$ | 2 | 1 | −1 |
| $I,0,C$ | 2 | 1 | −1 |
| $I,0,J,0,C$ | 1 | −1 | 1 |

The three disjoint columns vanish under the comparison. Rank and nonnegativity therefore give exactly
$$
 216w=m+\sum_C t_C d_C,\qquad -1\le t_C\le 1
$$
at the level of probability tables. A realizable book must also respect local order. Its second-door fractions on the first and last routes are $(6+t_C)/12$ and $(1+t_C)/2$.

Every changed pair of doors has fixed total weight and is evenly split at $q$. Strict concavity gives a unique maximum of **single-path entropy** at $t=0$, attained by the reference traversal. Equivalently $H(w)-H(q)=-D_{\rm KL}(w\Vert q)$ because the entries of $\log q$ agree within each changed pair. Adding any function of the eleven [fixed path totals](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/FORWARD.md) preserves this result. The checker verifies invariance against both signs of every column.

## One word per shared history

Each [recovered path](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/PASSIVE.md) has a place in each book it touches. Order paths by those places and take transitive closure. The orders yielding these books are precisely its linear extensions. Every such order can be reached by moving the desired first path left over incomparable ones, then repeating on the remainder. Incomparable paths use disjoint working homes. Swapping two adjacent such paths changes neither path nor any later door. The collector is a sink.

Choose the least buyer word in lexicographic order $0<7<33<65$. The choice is only for counting. It supplies no observable time. Maintain the four next doors and a set $B$ of blocked buyers, initially empty. A buyer $b$ outside $B$ is allowed. After its purchase set
$$
 B'=\{c:(c\in B\ \text{or}\ c<b)
       \ \text{and the current routes of }b,c\text{ use disjoint homes}\}.
$$

Indeed, a proposed next buyer is blocked exactly when its next path could be moved to the left across a suffix beginning with a larger buyer. The last purchase either starts such a suffix or extends one. Disjointness is the same before and after that purchase since the path up to a first contact uses only untouched doors. On a miss the path is unchanged. This proves the update by induction. Any smaller extension has a first difference where it takes a smaller available buyer from later in the original word. That later path could cross all intervening purchases and would have been blocked. Conversely a blocked move certifies a smaller word. Two occurrences of the same buyer cannot cross each other since both use its home.

The reachable graph has 161 vertices and 471 edges, all with a return to the initial vertex. Walks from there count distinct signed histories once. As a separate check the reader groups all 4,096 length-six words by their actual four books. Exactly the first word in each of 1,113 groups is accepted.

## The rate of growth

Let $L_n$ count distinct histories for $n$ grants with the three exact tables. Take $n$ through multiples of 216. Give an edge $e:i\to j$ weight $x_e\ge0$ with total weight one and arrivals equal to departures $x_i$ at each vertex. Sum the edges carrying the same numbered path to obtain $w$. Subject to the three tables,
$$
 \lim_{n\to\infty} \frac{\log L_n}{n}
   = \max_x h(x),\qquad
 h(x)=\sum_{e:x_e>0} x_e\log(x_i/x_e).
$$
The entropy of the uniform distribution on these histories is $\log L_n$.

**Upper bound.** Fix integer edge counts. The ordered lists of outgoing edges at the vertices determine the walk. The product of their multinomial counts is at most $\exp(nh)$ evaluated on the observed fractions. This follows by assigning each list its own empirical probabilities. There are at most $(n+1)^{471}$ count vectors. The imbalance at each vertex is at most one visit, so every limiting fraction vector is a circulation. Compactness and continuity give the upper bound.

**Lower bound.** For positive rational feasible weights take integer counts in these proportions. Choose a last departure at each noninitial vertex along a tree toward the initial vertex. Freely permute the other departures. Following the lists from the initial vertex consumes all counts. It can stop only there by balance. Any unused departures would leave the last departure at their vertex unused. The remaining counts would be balanced, so the unused tree edges would lead back to an unused departure at the stopping point.

Each reserved last departure costs at most a factor $n+1$. Under each row's empirical probabilities its observed counts form a mode of the multinomial distribution, by transferring one count from a surplus to a deficit. The mode has probability at least the reciprocal of the number of possible count vectors. Thus at least
$$
 \exp(nh)/(n+1)^{471+160}
$$
distinct walks are obtained. One positive rational circulation is certified below. Mix it in with arbitrarily small weight and approximate in the rational affine space of the equalities to approach any maximizing circulation. For each fixed rational approximation use as many whole multiples of its denominator and 216 as fit. Append reference traversals for the bounded remainder. The prefix ends at the initial vertex and the prefix lengths in every book are fixed by the tables. Distinct prefixes therefore remain distinct. This proves the lower bound.

## Bounds on the maximizing exit frequencies

The [integer witnesses](bounds.json.gz) contain a positive count for every edge and seven triples $(c,y,g)$ scaled by $10^{15}$. The order is the graph traversal in [count.py](count.py) and the sorted paths in [exits.py](exits.py). Numerical optimization was used to find candidate weights. Only the following rational checks on the saved integers enter the proof.

* **Attainment of a lower bound.** The counts balance exactly, sum to $108\,000\,000\,000\,000$ and give all $t_C=703/50000$. To bound $h$ below, reduce each log ratio to powers of two and a ratio $r$ between 1 and 2. Sum the positive terms of $2\operatorname{atanh}((r-1)/(r+1))$ through degree 45, rounding each down. Use the same bound for $\log 2$.
* **Upper bounds.** For an edge from $i$ to $j$ carrying path $p$, set $W_e=\exp(y_p+g_j-g_i-c)$. Each exponent is nonpositive. The checker verifies $\sum_{e:i\to *} W_e\le1$ at every vertex by taking reciprocals of lower bounds for the positive exponential series through degree 60. All series operations round inward on a grid of $10^{-21}$ before taking the reciprocal.

For a circulation, the entropy inequality on each row gives $h\le-\sum_e x_e\log W_e=c-y\cdot w$ since the vertex terms cancel. For a finite walk, products of the $W_e$ sum to at most one over walks of fixed length from the initial vertex. On a region where $c-y\cdot w\le U$ each product is at least $\exp(-nU-\operatorname{range}g)$. The number in the region is therefore at most $\exp(nU+\operatorname{range}g)$ even with unknown endpoint.

The first triple has $y\cdot d_C=0$ for all three columns. Together with the positive counts it gives, in nats per grant,
$$
 1.0900524616401 < \max h < 1.0900524616404 .
$$
Each other triple bounds one of the six regions $t_C\le0.0140$ or $t_C\ge0.0141$. The other two coefficients vanish exactly and the slope in $t_C$ points toward the boundary of that region. Substitution at the boundary gives $U<1.090052461625$ in every case. Consequently **every** maximizing circulation has
$$
 0.0140<t_C<0.0141
$$
for every terminal leaf. This is the claimed exit interval.

**A finite comparison.** Multiply the positive counts by 100, so $n=10\,800\,000\,000\,000\,000$. Each endpoint cost is below four nats. The fraction of distinct matched histories outside the open box is at most
$$
 6(n+1)^{631}\exp\{4-n(1.0900524616401-1.090052461625)\}<e^{-100000}.
$$
The checker uses $\log(n+1)<38$ and $\log 6<2$. This is a counting bound under uniform weighting. The experiment did not run that many grants.

## Equal weight per grant order

A second possible source chooses each buyer independently with probability $1/4$. Condition the resulting words on the same three tables at $n=216k$. Now every compatible ordering of a history contributes. In the first native control the three histories in reference, plus, minus order have respectively **31,104,000, 46,656,000 and 13,824,000** compatible words per traversal. To reproduce these integers, put a dependency on the preceding path at each visited worker. Sum the counts for removing each possible first path and use count one for the empty remainder. The recursion in `order_count` caches by remaining paths.

**Finite concentration.** In the unrestricted graph on the 54 openings, each buyer permutes the openings and the graph is strongly connected. Use every edge $k$ times. The same last-departure argument gives a probability of at least $(n+1)^{-216-53}$ for matching the tables, since this flow has entropy $\log 4$.

Fix a direction $d=d_C$. At opening $s$ and buyer $b$ let $p(s,b)$ be the numbered path and $T(s,b)$ the next opening. Solve for $a$ with $a(0000)=0$ so that
$$
 Z(s,b)=d_{p(s,b)}+a(T(s,b))-a(s),\qquad \sum_b Z(s,b)=0.
$$
The checker solves by rational elimination and verifies all rows. For all three directions the largest within-row range is $R=1578929197/755159085$, with $27^2R^2<3200$. On a matched word the totals of issues at each home are multiples of three. Hence the doors return, the correction telescopes away and the average score equals $d\cdot w=t_C/27$.

Before conditioning, the log moment generating function of each increment given the past has value and derivative zero at the origin. Its second derivative is a variance under exponential tilting, at most $R^2/4$ by taking the midpoint of the interval as center. Iteration therefore bounds the moment generating function of the sum by $\exp(n\lambda^2R^2/8)$. Apply the exponential Markov bound with $\lambda=4u/(27R^2)$ to either sign. Summing over the three directions and dividing by the lower bound on the matching probability gives
$$
 \Pr\{\max_C |t_C|\ge u\mid\text{tables match}\}
 \le 6(n+1)^{269}\exp(-nu^2/1600),\qquad u>0 .
$$
At the same finite $n$ as above and $u=0.001$ the bound is below $e^{-100000}$. Thus equal orders predict a second-door fraction within 0.05 percentage points of half on the five-issue route with this confidence, while equal histories put it above 50.700% with the same confidence. The two prepared measures give different answers to an observer question.

## A short reading with a restricted menu

Condition instead on the four distinct native histories of one arm of the [432-grant control](README.md#two-controls-on-the-reference-law), keeping the fixed origin. Weight each by one, or by its number of possible orders as computed above. After 108 issues observer 0 has 105 receipts in every case. Its 109th issue either follows a receipt from 7 or starts a grant. The probability of the receipt from 7 is

| Arm | Equal histories | Equal orders |
|---|---:|---:|
| Reference | $1/2$ | $156/161$ |
| Plus | $1/2$ | $156/161$ |
| Minus | $1/2$ | $21/41$ |

These exact probabilities use the restricted menu for one traversal. They give a short test of reweighting the same possible records. The concentration argument above uses the much larger set of all histories satisfying the tables.
