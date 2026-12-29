# A held flight-time prediction without terrestrial masses

On the [four recorded releases](../README.md), A pays catcher **33360903** directly and B pays **32674310** directly, in either order. Suppose the nominal sign-aligned readings $H=1$ and $L=2/3$ measure translational stopping energies, each pair has balanced momentum against the same reference species, and the candidate freely coasts before capture. In a common measuring frame, independently establish that A's direct flight has the same length across orders, and likewise for B. The two links may have different lengths. Actual travel durations require calibrated timing and controlled endpoint delays.

| Ratio of physical flight durations | Exact squared range | Approximate duration ratio |
| --- | --- | --- |
| $A =$ A matched / A crossed | $289/264\le A^2<3/2$ | $1.04628$ to $1.22474$ |
| $B =$ B crossed / B matched | $5043/3718\le B^2<3/2$ | $1.16463$ to $1.22474$ |

These use **no measured terrestrial masses**. If all three candidate masses are strictly positive the lower limits are also strict. The ordinary inclusive task-price meter gives $X=Y=1$ for all four products; applying the same physical interpretation to those readings predicts $A=B=1$.

**One measurement forecasts the other.** Let $R\ge5/12$ be the reference rest energy in high-work units. For candidate work $x$ and reference work $y$, the squared momentum in units with $c=1$ is $y(y+2R)$, the candidate mass is $M=[y(y+2R)-x^2]/(2x)$, and its squared speed is $y(y+2R)/(M+x)^2$. Durations vary inversely with speed at fixed flight length. Substitution gives

$$
 A^2=\frac{144(R+1)^2(3R+1)}{(2R+1)(12R+13)^2},\qquad
 B^2=\frac{(3R+1)(18R+13)^2}{36(2R+1)(3R+2)^2}.
$$

Both increase strictly with $R$. The logarithmic derivative of $A^2$ is $2/[(R+1)(12R+13)]+1/[(3R+1)(2R+1)]$. For $B^2$ it is $(18R^2+45R+20)/[(3R+1)(2R+1)(18R+13)(3R+2)]$. The common upper limit holds as $R$ tends to infinity, and $B/A=1+5(6R+5)/[72(R+1)(3R+2)]>1$. An independently measured $A$ therefore fixes the prediction for $B$ without a second fit. For example, a hypothetical $A$ between 1.10850 and 1.10853 requires $B$ between **1.19316 and 1.19321**.

The direct receiver's paid contact and three door-price savings agree across the two orders. The [paid echoes](../echo/README.md) return at the same emitter credit and can carry different handling delays. Those records measure capture and reply, leaving both free-flight duration ratios unresolved. The separate [terrestrial-hierarchy forecast](../SPEED.md) assumes a different conversion from task savings to stopping energies.

Run `python3 -IBS check.py` here to replay both priorities from the original books, the duration orientations, the exact endpoints and a rational interval prediction. [Reader](check.py)
