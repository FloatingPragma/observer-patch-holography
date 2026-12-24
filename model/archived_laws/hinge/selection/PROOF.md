# Which reply probabilities does the signed menu permit?

[Hinge](../README.md) · [Selection by entropy](SELECTION.md) · [Commands](../signed_service.py) · [Finite check](certificate.py)

**Cells 0 and 1 can test the same conditional prediction in two orders.** On the T preparation below, ask cell 1 for $X_1$. After a negative reply, the chance that cell 0 returns $Z_0+$ is $9/25$ if both replies are possible and the stated equivalences hold. A separate entropy argument selects the same meter without assuming both replies.

## What the observers compare

Use the five cells 0, 1, 2, 3 and 5 in the numbering of [the screen](../screen.py). A trial starts with a fresh [integer memory](../memory.py). Both central cells receive the sign of every comparison directly or through a copy. Each cell clocks the posts it receives. The order test matches signs with their questions, including preparatory signs, while retaining the actual order in each journal.

For question $A$ let its **name** be the ratio $n(A)/n(I)$ computed from earlier reports by `memory.check`. A one-cell question is sharp. A two-cell question on facing axes is weak. The [scheduled trials](../signed_service.py) specify the apparatus, resets and orders. The following restrictions define the probability laws compared here.

* One function $f$ gives the mean reply to each sharp name and a second function the mean for each weak name. Both are odd, take values in $[-1,1]$ and give zero at zero. The sharp meter gives $+1$ at the positive pole.
* The current conditional probabilities depend only on type and name. They cannot use the later questions, the rest of the prefix or a private selector. Matching names across different histories is an assumption on access to memory.
* The two terminal orders, and the specified delays of a helper, have the same **joint probabilities** when the corresponding sign occurrences are matched. This comparison includes the contacts. A path with zero probability contributes zero.

The labels below identify equal requests. Their values supply no probabilities to the calculation. The comparison algebra and update are inputs. The proof does not derive them from settlement.

For the table, write $W=X_0Z_1$, $L=Z_0X_2$, $R=X_1Z_3$ and $F_0=Y_0Z_5$ for the four weak commands. Each comma separates successive questions. A pair such as ZX asks Z at the left endpoint and X at the right. Both terminal orders occur.

| Preparation | Ordered questions before the terminal pair | Endpoints and pairs |
|---|---|---|
| T | $Z_0,Y_1,W,X_1,Y_1,W$ | 0 and 1, all nine |
| U | $Y_0,Y_1,Y_3,R,X_3,W$ | 0 and 1, all nine |
| D | $Y_0,Y_1,Y_2,L,Z_2,Y_3,R,X_3,W$ | 0 and 1, all nine |
| F | D followed by $Y_5,F_0$ | 0 and 5, YZ |

On D the helper $X_3$ can also follow $W$, or follow the first terminal answer when that question is $X_0$ or $Z_1$.

## Eight rows that constrain the meters

Use the following notation for the unknown sharp means, component by component.

$$
(c,s,p,e,m,j,t,q,g,h)
=f(3/5,4/5,9/25,8/17,16/25,40/41,9/41,5/13,20/21,5/21).
$$

For the T rows take preparatory signs $+,+,+,-,+,+$. Use positive signs on U and on the early D preparation. In each row $A$ and $B$ are the two terminal questions in the displayed order. For each pair of answers $i,k$ in $\{+1,-1\}$, equate the probability of that pair computed in each order.

$$
(1+i f(A))(1+k f(B\mid i))=(1+k f(B))(1+i f(A\mid k)).
$$

| Trial | Names of A, B | B given A+, A− | A given B+, B− | Consequence |
|---|---|---|---|---|
| T.ZX | 9/25, 0 | 8/17, −1 | 1, −7/25 | $(1+p)e=1-p$ |
| T.ZY | 9/25, 3/5 | 15/17, 0 | 3/5, −3/5 | $p=c^2$ |
| T.YY | 12/25, 3/5 | 35/37, −5/13 | 4/5, −4/5 | $f(12/25)=cs$, then $(1-cs)q=s-c$ |
| U.XY | 16/25, 9/25 | 9/41, 1 | 8/17, 1 | $2m=(1+p)e+1-p$, $2p=(1+m)t+1-m$ |
| U.XZ | 16/25, 4/5 | 40/41, 0 | 4/5, −4/5 | $m=s^2$, $2s=(1+m)j$ |
| D.XZ | 20/21, 20/21 | 40/41, 0 | 40/41, 0 | $2g=(1+g)j$ |
| D.YY | 5/21, 5/21 | 5/13, 0 | 5/13, 0 | $2h=(1+h)q$ |
| D.XY | 20/21, 5/21 | 9/41, 1 | 12/13, 1 | $2h=(1+g)t+1-g$ |

The T and U preparations consist of fair requests. The first five rows give $c^2+s^2=1$. Applying the D rows requires access to their preparing signs.

## Delaying the helper

Fix the first seven signs of D.XZ positive. If $X_3$ precedes $W$, the first sign is fair. The conditional mean of $W$ is $w$ after $X_3+$ and $-w$ after $X_3-$. Put $W$ first instead. It is fair. Given $W+$ let $r$ be the conditional mean of $X_3$. When $X_0$ is asked between the two, its mean is $s$ and the conditional means of $X_3$ are $m,-m$. The registered orders agree on the positive pair and its marginal over $X_0$, giving

$$
(1+w)/4=(1+r)/4,\qquad 2r=(1+s)m-(1-s)m,\qquad w=s^3 .
$$

[HingeAccess.lean](HingeAccess.lean) proves this implication and shows that $w=\pm1$ forces $c=0$. These statements hold even if one answer is impossible.

For $c\ne0$, both replies to the active contact have positive weight. [Facing.lean](Facing.lean) eliminates the eight rows. One intermediate equation is

$$
(c+1)\big(4+c-3c^2-(5-c)s\big)=0 .
$$

Together with the unit circle this leaves $(c,s)=(3/5,4/5)$ or $(-1,0)$. To determine the remaining sharp means, [the certificate](certificate.py) uses the other menu rows, including the F trial on cells 0 and 5. It substitutes only when a residual in one unknown is linear with a nonzero coefficient. It verifies the complete joint law of each branch across all 80 programmed orders and delays, including the zero-weight cells. The delayed sharp name $64/125$ and the active weak name $16/25$ both have mean $s^3$ by the helper comparison.

## A test of support

In T.ZX, $X_1$ is fair and $Z_0+$ is certain given $X_1+$. Thus

$$
\Pr(Z_0+\mid X_1-)=2\Pr(Z_0+)-1=p=c^2 .
$$

Both replies possible after $X_1-$ give $0<p<1$. This excludes both $c=0$ and the root $c=-1$. [Support.lean](Support.lean) proves the resulting predictions $p=9/25$ and $\Pr(W=X_3)=189/250$ on the aligned preparation. The [entropy comparison](SELECTION.md) supplies a distinct, conditional reason to select this branch.

## Which update is assumed?

[Undo.lean](Undo.lean) concerns the integer update class. Suppose a compatible pair transforms by a symmetric matrix with diagonal $a$ and off-diagonal $\pm b$, and a conflicting entry is multiplied by $d$. Opposite signs undo the operation up to a common scale if $a^2-b^2=d^2$. With integers $0<b<a$, $0<d\le3$, the only choice is $(5,4,3)$. The admissible triple $(5,3,4)$ shows why the bound matters. From a fair name the probability of an opposite reply on immediate repetition is $(1-(b/a)^2)/2$, giving $9/50$ and $8/25$ respectively. In the sharp case zero scale and zero retained conflicting amplitude give $a=b$, $d=0$.

This restricts a declared class of updates. The [scorecard](../SCORECARD.md) distinguishes that algebraic statement from the origin of the class and from the conditions for [maximum randomness](SELECTION.md).
