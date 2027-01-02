# How well one observer could identify the order

**2a and 2b · [The 19 matching histories](NESTED_GAPS.md).** Suppose a local instrument can compare the lengths of its own receipt gaps and the two clocks are affinely related within each release. How reliably could **one** station tell which merged order occurred before hearing from the other? The rate and origins may vary arbitrarily across releases and can depend on the gaps. The gap lengths themselves can be correlated random variables.

The [archive](nested_gaps.json.gz) establishes the orders and identical local records. The duration readings and any upper bound on their variation are hypotheses. In particular there is no evidence here that an instrument supplied by the law measures the proposed durations.

Let $C$ bound the longest divided by shortest of the five positive local gaps, separately at each station on each release. Choose the reporting station by a fair coin independent of the completed trial. A single bit from that station suffices to attain these sharp guarantees.

| Upper bound $C$ | Thresholds $K$ | Guaranteed probability of correct order |
|---|---:|---:|
| $C\le 2$ | 0 | No affine fit |
| $2<C\le 1+\sqrt 3$ | 1 | 1 |
| 3 | 2 | $3/4$ |
| 4 | 3 | $2/3$ |
| 5 | 4 | $5/8$ |
| 10 | 11 | $6/11$ |

The guarantee holds conditional on **every** admissible trial. No frequency for the two orders is presumed. The worst-case upper bound below allows the observer to read all five local durations. It requires that the launch label, the comparison rate, the other station's readings and the merged order are unavailable to the observer.

## Two local ratios

On the joint 1477 preparation write $A=5170$, $B=4720$. Their receipt orders are $X=$ ABBBAAABBBAA and $Y=$ BBAAABBBAAAB. Denote the five successive local gaps by $a_i,b_i$ and multiply A gaps by $r>0$ to compare in B units. The first two containments give

$$
\begin{array}{lll}
X:&r a_1>b_1+b_2,& r(a_2+a_3)<b_3,\\
Y:&r(a_1+a_2)<b_2,& r a_3>b_3+b_4.
\end{array}
$$

Put $u=a_1/a_3$, $v=b_2/b_3$. Even without a variation bound, $u>v$ on X and $u<v$ on Y. Applying $z\mapsto z/(1+z)$ gives bounded readings. Their expectations have opposite strict orders. It is impossible that both stations retain their own marginal ratio distributions across X and Y. This argument needs neither finite mean durations nor independence. Replacing $a_1,b_2$ by $a_4,b_5$ and using the last two containments gives another such test.

For bounded variation put $m(z)=\max(1,z)/C$, $h(z)=z/(1+m(z))$, $k(z)=z+m(z)$. All ratios lie in $[1/C,C]$. For example $a_2/a_3\ge m(u)$ and both $b_1/b_3,b_4/b_3\ge m(v)$. Division therefore gives the stronger conditions

$$
 X:\ h(u)>k(v), \qquad Y:\ h(v)>k(u).
$$

For $C\le2$, $h(C)=C/2\le2/C=k(1/C)$, ruling out either order. For $2<C\le1+\sqrt3$, the two inequalities $h(1)\le k(1/C)$ and $k(1)\ge h(C)$ force $u>1>v$ on X and $v>1>u$ on Y. Each station can use the sign of one local difference.

## Error tolerance when the stations compare

On X let $w=\sqrt{u/v}$. Then
$$
 w^2>(1+u/C)(1+1/(Cv))\ge(1+w/C)^2
 \quad\Longrightarrow\quad w>C/(C-1).
$$
On Y interchange $u,v$. Thus a joint comparison of the two measured ratios still gives the correct sign if each lies between the true ratio divided and multiplied by $C/(C-1)$. For example, at $C=3$ the two true ratios differ by more than a factor $9/4$ and factors up to $3/2$ of uncertainty in each **ratio** are harmless.

This threshold is sharp for the two ratios. For any larger error factor choose $u$ between $C/(C-1)$ and the smaller of that factor and $C$, with $v=1/u$. Then $h(u)>1>k(v)$. The construction below realizes X and the swapped pair realizes Y. Both readings can be reported as 1 in both cases.

## The optimal vote for arbitrary C

Take $C>2$. Start at $d_0=1/C$. While $k(d_i)<h(C)$ take

$$
 d_{i+1}=h^{-1}(k(d_i)).
$$

Both functions are strictly increasing, and each new cut exceeds its predecessor by more than $1/C$. Stop at index $K$. Define $D(z)$ to be the number of cuts $d_1,\ldots,d_K$ strictly below $z$. On X, $D(u)\ge D(v)+1$, since $v\ge d_{D(v)}$ and $h(u)>k(v)$. On Y the inequality reverses. Endpoint ties obey the same rule.

Draw a threshold uniformly from the $K$ cuts after choosing the station. Ask whether its local ratio exceeds that threshold. Count yes from A or no from B as a vote for X. Otherwise vote Y. On X the probability of being correct is

$$
 \tfrac12+\frac{D(u)-D(v)}{2K}\ge \tfrac12+\frac1{2K}.
$$

On Y the difference changes sign. For ratio measurements reported as intervals, comparisons crossing a threshold remain unresolved. If a forced decision is used, one can deduct the probability of an unresolved threshold from the guarantee.

A consequence for the two marginal laws is

$$
 \operatorname{TV}(u_X,u_Y)+\operatorname{TV}(v_X,v_Y)\ge 2/K .
$$

Indeed, subtract the two expected rank differences and use that $D/K$ lies between zero and one. In an equal mixture of the orders, even an unbounded instrument reading only the identical native records at the selected station has success probability $1/2$.

## Why no larger guarantee follows

Choose $z_0=d_0,z_K=C$. Moving backwards choose $z_i$ strictly between $d_i$ and $k^{-1}(h(z_{i+1}))$ for $i=K-1,\ldots,1$. These intervals are nonempty by the recursion. Thus $h(z_{i+1})>k(z_i)$ at every step. For X take the $K$ pairs $(u,v)=(z_{i+1},z_i)$ equally often. For Y take the swapped pairs. Each station sees $K$ distinct values with $K-1$ shared, so each total variation is exactly $1/K$.

These choices fit **all twelve receipts**. For either order assign

$$
 a=(u,m(u),1,u,m(u)),\qquad b=(m(v),v,1,m(v),v),
 \qquad r=\frac{1+v+m(v)}{1+u+m(u)}.
$$

Each station's five-vector depends only on its own ratio and has contrast at most $C$. On X put $\epsilon=ru-v-m(v)=1-r(1+m(u))>0$. Start A at zero and B at $\epsilon/2$. On Y put $\epsilon=v-r(u+m(u))=r-1-m(v)>0$. Start B's **second** receipt at zero and A's first at $\epsilon/2$. In each case extending by $ra,b$ leaves the required alternating strict containments, with $\epsilon/2$ to either boundary. Thus the complete local vectors share the same overlap as the ratios. With equally likely orders even an optimal one-station decision can succeed with probability at most $(1+1/K)/2$ on this family.

The construction is a control for the timing assumptions. The 19 archived releases comprise five X and fourteen Y. They do not supply a measured distribution of durations or a randomized trial.

Run **python3 -IBS one_vote.py**. The [reader](one_vote.py) checks both priorities, the two orders on the matched records and rational witnesses for the sharp bounds.
