# Can one regional reader be stationary throughout the survey?

**The existing reader is stationary only at its reference.** For the
[one-echo comparison](README.md) write $t=qr^2$, $h=23/64+t/2$,
$B=\ln2$, and $H$ for binary entropy in nats. R's five answers have
probabilities $h,(1-h)/4,\ldots,(1-h)/4$. With the four-completion
edge term $C=2Bh$, the derivative of $S_R+C$ is
$\tfrac12\ln((1-h)/h)$. It vanishes only at $t=9/32$. Moving the
reference separately at every radius verifies different tangents.

**Exact reference obstruction, even with unlimited copies.** Require
the actual measured reference frequencies $1/2,1/8,1/8,1/8,1/8$,
the same five answers and the same edge law. The resolved conditional
entropy is at most $2B$, hence
$$
 S_R+C\le H(h)+2B\le 3B.
$$
The reference saturates both bounds. At every other return probability
the first upper bound is strictly below $3B$. No choice of hidden
randomness, feedback or extra samples can keep the total stationary
on an interval containing the reference. Even between two points one
cannot retain this absolute total. A stationary tangent at separate points
is weaker. The interval construction below necessarily changes the
reference frequencies and its absolute entropy.

**2a · A finite obstruction.** Keep the five-symbol R receiver and edge
term. Any fixed protocol that consumes at most $n$ independent binary
returns of unknown rate $t$, and has no other setting-dependent inputs,
gives polynomial output probabilities $p_i(t)$ by summing over the
$2^n$ padded words. This includes private randomness and adaptive gates.
Every nonzero probability is positive on the open interval. Entropy cannot
have constant nonzero slope on any open subinterval. Indeed analytically
continue $\sum_i p_i\log p_i$ around any complex root of a nonconstant
probability, avoiding the other roots. A polynomial target has zero change.
The logarithms change the sum by $2\pi i\sum_i m_i p_i$ with nonnegative
root multiplicities $m_i$, some positive. This contradicts positivity at
the real starting point. The same argument allows any polynomial edge
term. More samples at a bounded number of copies cannot give an exact
interval identity of this form.

## Several isolated references with no retuning

Keep the same overall flag and fair first answer. Determine the second
answer privately from 256 independent live copies, regardless of the
flag. Let $P(t)$ be the probability of 64 through 74 hits. Send a one with
probability $f(t)=(1+P(t)-P(9/32))/2$. The controller uses the event
indicator in place of $P(t)$ here. The offset is dyadic and implementable
by fair UC turns. No value of $t$ is given to the controller.

Now $S_R+C=H(h)+2B+(1-h)(H(f)-B)$. The
[interval calculation](fixed.py) gives derivative signs $+,-,+,-$
at 0.257, 0.261, 0.270 and 0.285. Thus there is a second local maximum
and an intervening minimum in addition to the fair peak. The settings
were chosen to demonstrate this possibility. A surplus of stationary
points does not establish the dynamics of a source.

## A fixed filter giving exact stationarity on the entire interval

If the number of private matched copies has **finite mean but no fixed
upper bound**, the same five symbols can give the exact identity.
This is an apparatus control. It changes only the distribution of the
second answer. With $D=B-H(h)$ and $d=0.2874$, choose $0<f(t)<1/2$ by
$$
 H(f(t))=B+\frac{D-d}{1-h}.
$$
The maximum of $D$ is 0.287051 to six decimals. The minimum of
$D+(1-h)B$ is $\ln(4/3)>0.28768$ at $h=2/3$. Hence $f$ exists, is smooth
and lies between $10^{-5}$ and $0.49$ throughout. Direct substitution
gives $S_R+C=3B-d$ at **every** $t$. Retaining the two fair answers of
the original reader would rule this out.

Here is a construction that never feeds the unknown $t$ into a gate.
Write $A(x)=x(1-x)f''(x)/2$ and $b_n(x)=f(x)-A(x)/n$. Let $F_n(t)$ be
the expected value of $b_n(K/n)$ on $n$ binary returns. It tends uniformly
to $f(t)$. Given $2n$ returns with total fraction $x$, write $Z$ for the
fraction in a uniformly chosen half. The conditional distribution is
hypergeometric and independent of $t$. Put
$$
 d_n(x)=b_{2n}(x)-\mathbb E[b_n(Z)\mid x].
$$
Then $\mathbb E d_n=F_{2n}-F_n$ and $|d_n|\le M n^{-3/2}$ for
$M=\|A\|_\infty+\|A'\|_\infty+\|f'''\|_\infty/6$ or any larger bound.
Indeed $\operatorname{Var}(Z\mid x)=x(1-x)/(2n-1)$. Pair the $2n$
bits randomly and choose one per pair. The centered average is a sum
of independent fair signs divided by $2n$ over mixed pairs, so the fourth
moment is at most $3/(16 n^2)$ and the third absolute moment at most
$n^{-3/2}$. Taylor expansion cancels the order $1/n$ terms up to
$A(x)(1/(2n)-1/(2n-1))$.

Use $n=n_0,2n_0,4n_0,\ldots$. Before the trial choose the $2n$-copy
branch with probability $w_n=2M n^{-3/2}$ and return a one with probability
$1/2+d_n(x)/w_n$. On the remaining branch use $n_0$ copies and probability
$(b_{n_0}(x)-W/2)/(1-W)$ with $W=\sum_n w_n$. Large enough $n_0$ makes
all probabilities valid. The expectation telescopes to $f(t)$.
The expected number of copies is bounded by
$n_0+4M/[\sqrt{n_0}(1-1/\sqrt2)]$, independent of the live rate.
Fixed computable gate probabilities can be sampled by comparing private
fair bits with successive probability intervals until decided.

For a deliberately loose existence bound take $M=10^{26}$ and
$n_0=10^{24}$. The right side defining $H(f)$ has derivatives bounded
by $100,10^4,10^6$ from $1-h>1/8$. On the stated range of $f$,
$H'>0.04$, $|H''|<2\cdot10^5$ and $|H'''|<2\cdot10^{10}$.
Implicit differentiation gives $|f'|\le2500$, $|f''|<4\cdot10^{13}$
and $|f'''|<10^{25}$. These bounds suffice, with $W<10^{-5}/2$.
The exact protocol is an existence proof. The [numerical check](fixed.json)
also gives bounded alternatives on a 101-point grid. At 16, 64 and
256 copies some corrected coefficients are negative, so the check floors
them at $10^{-5}$ and retains the original minima. At 1024 copies no floor
is active and the worst sampled error is below $5.8\cdot10^{-6}$ nats.

**2b · Physical implication.** The same R contact transcript and the same
meter on the main source can coexist with these different entropy slopes.
All extra copies, private memory, work and their timing are supplied.
The extra observations must be hidden from R. If a region includes their
cost or their records, the proof gives no invariance of that region's
energy or entropy. In particular this does not derive a new physical
area law. It isolates the missing requirement that the actual regional
algebra and its energy accounting select the reader and its redundancy.
A receiver with additional setting-dependent observations, a coherent
cross-copy input, or a different edge rule is outside the finite obstruction.

Replay from the RER root.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skycontrol.fixed
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skycontrol
~~~
