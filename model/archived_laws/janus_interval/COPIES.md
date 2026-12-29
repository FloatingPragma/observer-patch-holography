# Can a reader reproduce the clock without seeing the starting direction?

**Yes, with four fresh preparations for the short response and three for the long one.** These counts are necessary and sufficient on the blind interface below. The [actual clock](law.py) uses the recorded starting direction to choose the questions. Its two-step response has a memory resource that a single fresh Janus input lacks.

This is a finite calculation about the endpoint probabilities of [Janus Interval](README.md), an experimental relative of Janus. The final law is open. The [exact check](test_copies.py) enumerates the Janus service. The blind experiment is a comparison instrument. No settled observer is assumed to have a device that copies an unknown quantum input.

## 2a · Specify what the reader may know

A preparer selects one of the twelve directions $p$ and independently prepares it $n$ times. The reader knows which response to produce, $H$ or $F$. It has no earlier record of $p$. It may ask each fresh preparation one [Janus question](../janus/MEASUREMENTS.md#the-full-page), keep both signs, adapt future requests to those answers and use independent randomness. It must output one direction $r$ every time. Require the exact [endpoint table](DERIVATION.md) at every $p$. This test does not require the same intermediate transcript.

Let $K=U+xV+yW$. Choose two different axes. On each, prepare its two directions with equal probabilities. Both mixtures have zero mean, so any one fresh question gives the same page distribution on both. But their endpoint distributions under $K$ have total variation distance $y$ for $y\ge0$. The constant part cancels, the vector part vanishes and the two input distributions have disjoint support. The distance is $1/8$ for $H$ and $1/64$ for $F$. Carrying the whole previous page matters.

## A constraint before any search

For a fixed output $r$, every such procedure has a positive effect $E_r\le I$ on $n$ copies of the qubit description of $p$. Indeed a branch multiplies the independent one-page probabilities, each given by the Janus effect for that request and signs. Tensor the effects along the branch, weight by its independent choices and sum branches producing $r$. Summing all outcomes gives the identity by backwards induction. This uses the finite probability formula as a representation. It imposes no quantum dynamics on the law.

For $n\le3$ average the effect over the five rotations around $r$. This preserves the required probabilities because the rotations permute the allowed inputs and the target depends only on $p\cdot r$. In the symmetric subspace take the normalized basis indexed by how many factors point along $r$ in the spin basis for that axis. A matrix element with indices $j,k$ gains phase $e^{2\pi i(j-k)/5}$ under one such turn, up to reversing the turn convention. The average kills every off-diagonal element. Thus for $t=(1+p\cdot r)/2$ the probability has the form

$$
\sum_{j=0}^n b_j {n\choose j} t^j(1-t)^{n-j},\qquad 0\le b_j\le1 .
$$

There are four allowed values of $t$. At $n=3$ these determine all four coefficients. In increasing order the coefficients are

$$
\frac1{12}\left(1-3x+2y,\ 1-x+4y,\ 1+x-14y,\ 1+3x+8y\right).
$$

For example, solve by inserting $p\cdot r=-1,-1/\sqrt5,1/\sqrt5,1$ into $(1-y)/12+(x-y)p\cdot r/4+y\,\mathbf1_{p=r}$. The cubic interpolating the indicator is $(1+c)(5c^2-1)/8$ with $c=p\cdot r$.

- **Short.** Three inputs require $14y\le1+x$. The coefficients for $H$ are $(2,5,-2,11)/48$. The negative entry rules out three inputs, hence also fewer since spare inputs could be ignored.
- **Long.** For $F$ the coefficients are $(27,32,27,42)/384$. Their third difference is nonzero. No quadratic gives these four values, excluding two inputs.

**Direct check with classical replies.** Fix the output to port 0. On each branch of a decision tree the requests and answers are fixed. Its likelihood, up to a nonnegative constant independent of $p$, is a product of $(1+p\cdot v)/2$ over signed requests $v=wq$. Each extra sign label contributes a constant factor. The product ignores order, even when the choice of a later request depended on previous signs. Pad shorter branches with ignored questions. Average the likelihood over each of the four latitudes and apply the same linear interpolation as above. Direct enumeration from the native pole table gives zero third difference for all 78 multisets of two requests and nonnegative $b_2$ for all 364 multisets of three. Both constraints pass to sums of branches with nonnegative weights. This second proof of the exclusions needs no quantum representation.

There is also a limit on refinement. Take two adjacent directions with cosine $c=1/\sqrt5$. For the event of outputting the first direction, the difference between the two input probabilities is $D=y+(x-y)(1-c)/4$. The squared overlap of the two product vectors is $a^n$ with $a=(1+c)/2$. The difference of their rank-one projectors has trace zero, rank at most two and $\operatorname{Tr}[(P-Q)^2]=2(1-a^n)$. Its nonzero eigenvalues are therefore $\pm\sqrt{1-a^n}$. Any effect between zero and the identity gives $|D|\le\sqrt{1-a^n}$. As the endpoint family approaches the identity, $D$ approaches one. No fixed finite number of fresh inputs can reproduce arbitrarily short intervals on this blind interface.

## A construction using only fresh Janus answers

Choose one uniform direction $q$ independently of the input. Request it on all $n$ preparations. Count how often the two signs agree. Use $q$ as the majority direction when more than half agree, and $-q$ when fewer do. With a tie choose uniformly among the ten oblique directions. Otherwise draw an output from this table. A ring means a uniform choice among its five directions relative to the majority direction.

| Response | Votes | Majority | Opposite | Acute ring | Obtuse ring |
| --- | --- | ---: | ---: | ---: | ---: |
| Short | 4 to 0 | $1-u$ | $u$ | 0 | 0 |
| Short | 3 to 1 | $v$ | $1-v-77/96$ | $77/96$ | 0 |
| Long | 3 to 0 | $1-w$ | $w$ | 0 | 0 |
| Long | 2 to 1 | $s$ | $1-s-25/192$ | $25/192$ | 0 |

$$
u=-1/16+77\sqrt5/1200,\quad v=-17/192+77\sqrt5/1600,\quad
w=(49+\sqrt5)/128,\quad s=(38+\sqrt5)/96 .
$$

The weights solve a linear matching problem. They are supplied settings. To verify them let $B_{qr}(j)$ be the decision probability after $j$ agreements and put $a_{pq}=(1+p\cdot q)/2$. Sum

$$
\frac1{12}\sum_q\sum_{j=0}^n {n\choose j} a_{pq}^j(1-a_{pq})^{n-j} B_{qr}(j).
$$

The check builds $a_{pq}$ directly from the native signs and pole weights, verifies every decision distribution and obtains all 144 entries exactly for each table. This proves achievability on the stated classical preparation menu. An endpoint match alone cannot distinguish this procedure from the history-dependent questions. The request transcript can. Independent clock calibration remains open.
