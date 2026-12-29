# Can late replies identify an opening?

**Janus Turn · 2a · Observer measurements.** Give a reader every newly authored word from entry $n+1$ onward, across the whole screen. Include routes, requests, signs and verdicts. Hide everything written earlier, including copies of those earlier words. Compare two specified openings under the same [vote rule](law.py) and the same choice of hand. With $n\ge1$ the total variation distance of the two reading distributions is at most

$$
\min(1,3k\varphi\rho^n),\qquad
\varphi=\frac{1+\sqrt5}{2},\qquad \rho=\frac{2+\sqrt5}{36},
$$

where $k$ counts the homes whose first active comparison takes a changed opening page on at least one contact. Count only the page addressed to that contact, including its second sign used for ties. One changed outgoing page gives $k=1$. Even two arbitrary opening preparations on $N$ homes give at most $\min(1,3N\varphi\rho^n)$ by mixing. With equal prior probabilities, the best chance to identify the preparation is one half plus half the total variation distance.

The opening is entry zero. The [delivery rule](../janus_exchange/law.py) gives active entries 1 through 5 on 20 homes and 1 through 11 on 80. The last entry after those is a receipt. Count by the original author's entry. A receipt at $n+1$ can contain a word from $n$, which would move the cut back one entry if disclosed. Forwarded openings would reveal the preparation directly.

For one changed page the bound at entry 2 is 0.57118 rounded up. At entry 11 it is below $2.48\times10^{-9}$, or below $1.98\times10^{-7}$ even for arbitrary openings on 80 homes. These are bounds under independent ideal draws. The [paired replay](README.md) instead keeps the draws identical to locate changes. Simply reversing an undisclosed fair opening verdict leaves its distribution unchanged.

## What survives one comparison pair?

Write $p$ for the entering direction and $a,b$ for the two signed replies. Only $b$ continues on its contact. Let $T$ be the vote, the sign of $D=b\cdot(a\times p)$ with the second sign on the last page deciding a tie. Use $h=+1,-1$ for the two hands and $h=0$ for an independent fair choice per pair (hand code 2). Set $\eta=\sqrt5/72$.

Sum the [joint law](ENTROPY.md#one-input-and-two-replies) over $a$. The twelve directions sum to zero and their outer products sum to $4I$. This gives

$$
\Pr(b\mid p)=\frac{1+3\rho\,p\cdot b}{12},\qquad
\mathbb E[T\,\mathbf1_{\{\text{last direction}=b\}}\mid p]
=\frac{h\eta}{10}\,\mathbf1_{\{b\ne\pm p\}} .
$$

For the second identity, ties have zero mean. For oblique $p,b$, reflection in their plane preserves the port set by the pentagon symmetry around $p$. It reverses $D$ while keeping the dot products. Only $h\gamma D$ in the joint law contributes, giving $h\gamma\sum_a |D|/144$. The two pentagons give $\sum_a|D|=16(\sin72^\circ+\sin36^\circ)/5$. The [enumeration](test_entropy.py) checks the finite table.

Thus $\Pr(T=t\mid p)=(1+th\eta)/2$, independent of $p$. Define three matrices on the twelve directions by

$$
U_{pb}=1/12,\qquad P_{pb}=p\cdot b/4,\qquad
E_{pb}=\mathbf1_{\{b=\pm p\}}/2-U_{pb}.
$$

They are mutually orthogonal projectors. They select constants, linear coordinates and even functions of zero mean. The outer product sum gives $P^2=P$. The conditional transition from $p$ to $b$ given vote $t$ is

$$
K_t=U+\frac{\rho P-th\eta E/5}{1+th\eta}.
$$

## How one input travels

At each home index the three comparison pairs by the **outgoing contacts of their second replies**. The first routing choice can differ between openings. Once made, it just permutes the three inputs into these slots. At most $3k$ slots start with different directions. At later entries the previous majority fixes the permutation regardless of the ordering of its three votes. Each outgoing contact feeds one incoming contact at its partner.

Reveal all individual votes through entry $n$ in this outgoing order, without the input labels. At each entry the votes have the same product distribution given the entire past. We can therefore use one common vote array for the two preparations. Given the array, the permutations after the first entry coincide. The conditional law of the continuing directions factors into independent chains along these permutations. Indeed the probability of each pair factors into the input-independent vote probability and the conditional transition $K_t$. Future votes give no further weight to earlier directions. This step uses the vote rule. A determinant chosen anew from incoming signals would require a different argument.

Along one such chain the product of $n$ conditional transitions is

$$
U+A P+B E,\qquad
A=\prod_{j=1}^n\frac{\rho}{1+t_j h\eta},\qquad
B=A\left(\frac{-h\eta}{5\rho}\right)^n\prod_{j=1}^n t_j .
$$

The greatest total variation distance between rows is exactly $\varphi A$. To see this, compare inputs $p,p'$. The even term cancels for opposite inputs. For different axes its difference is supported on those axes with magnitude $|B|/2$. There the odd difference has magnitude at least $A(1-1/\sqrt5)/4$, which is greater since $|B|/A\le\eta/(5\rho)<(1-1/\sqrt5)/2$. Summing absolute differences over each antipodal pair therefore gives the same answer as for the odd term alone. The distance is

$$
\frac A8\sum_b |(p-p')\cdot b|\le\varphi A,
$$

with equality at $p'=-p$ since $\sum_b|p\cdot b|=2+2\sqrt5$. For one step the maximum averaged over the revealed vote is $\varphi\rho=(7+3\sqrt5)/72$. The slot visited at each step is determined before its fresh vote. The conditional mean of $1/(1+t_j h\eta)$ is one, so $\mathbb E A=\rho^n$ even along the routed chain.

## From one chain to every later reply

Given the votes, couple the two endpoint distributions of each chain by assigning their common probability mass to identical endpoints. The chance of a mismatch is their total variation distance. Sum these chances over the at most $3k$ changed inputs and average over votes. When all endpoints agree, every next input and route agrees. Using identical fresh choices from then on makes all later authored words agree. The earlier hidden flags have already cleared and opening coverage depends only on the contacts. This proves the bound. Only the single-chain coefficient is asserted sharp.

The rate applies through the available entries, with the same argument for any longer sequence of these operations. It does not extend the settled books, erase their memories or measure an elapsed duration. The [experiment](README.md) compares different hands, which can remain distinguishable even after the opening contrast has decayed. The final law remains open.
