# Can another reader copy the middle direction?

**Janus v1 · 2a.** Yes, from the written page. Hide the page and pass only its effective qubit to a second reader. If that reader must preserve the repeat statistics exactly, the best guess among five directions succeeds with probability **1/5**. This limit allows every quantum instrument on that qubit, including a coupling to a new memory. It does not assume a rotation, a shared time or a choice of modular generator. The final law remains open.

[Repeat experiment](REPEATS.md) · [Attaining instruments](memory.py) · [Independent checks](test_memory.py)

## What information crosses the cut?

Take the same oblique middle comparisons as in the [repeat experiment](REPEAT_PLAN.md). Give the reader the first signed direction $p$ and the acute or obtuse class. There are five equally likely middle directions $v$. Freeze a guess of $v$ before revealing the final request. On repeats check whether the final signed reply equals $v$. The final axis is independent and uniform. It repeats with the same probability for every $v$, so selecting repeats preserves the original mixture.

* **Journal.** The middle request and verdict specify $v$. Both collecting homes can read it from a settled book with the last page masked. This is a retrospective reading. It does not date a second delivery before the last question.
* **Qubit alone.** Supply the [effective pure preparation](../../MEASUREMENTS.md#the-full-page) for $v$ to an instrument. It must return a qubit for the ordinary final probe, with no side information about $v$ and no control of the probe. Any auxiliary system starts independent of $v$ given the disclosed information. Allow a different instrument for every $p$ and class. Discarding all but a guess from its auxiliary output gives a five-outcome instrument.

If every repeat succeeds, every output marginal is the original pure state. Each Kraus matrix must therefore send each of the five rays into itself or to zero. A two by two matrix with three distinct eigenlines is scalar. Thus every outcome is independent of the label and the channel is the identity. Even an unobserved ancillary record cannot distinguish the five directions by a later measurement on that record alone.

The two procedures differ in an observable task. A law can use the classical page to route a later comparison. A calculation that replaces the page by its qubit summary first must account for the omitted information. Perfect repeats alone would allow a classical copy of the label.

## The sharp limit with imperfect repeats

Write $F$ for the mean probability of a successful repeat and $G$ for the probability of a correct guess. Both average over the five directions. Point the basis axis toward the ring, along $p$ for acute and $-p$ for obtuse. Set $g=1/\sqrt5$, $P=(1+g)/2$, $Q=(1-g)/2$. The five state vectors are
$$
 \psi_j=(\sqrt P,\sqrt Q\,e^{2\pi i j/5})^T .
$$
For each Kraus matrix of guess $j$ rotate both its input and output basis so that $\psi_j$ has real positive entries. Stack the entries in each of the four positions over all guesses and Kraus indices. Call these vectors $u,v',w,z$ in row order. Here $v'$ denotes a vector of matrix entries. Trace preservation gives
$\|u\|^2+\|w\|^2=\|v'\|^2+\|z\|^2=1$.
A random choice between instruments, including averaging over aligned first directions, just adds more indices with the square roots of their probabilities.

For a correct guess the input in those coordinates is $\psi_0$. For a repeat average the squared overlap with the input over the full ring. The three Fourier terms of orders $0,1,-1$ are orthogonal. Thus
$$
 5G=\|\sqrt P\,u+\sqrt Q\,v'\|^2+\|\sqrt P\,w+\sqrt Q\,z\|^2,
 \qquad
 F=\|Pu+Qz\|^2+PQ(\|v'\|^2+\|w\|^2).
$$
Replace all four vectors by their lengths. This bounds both quantities above. Write the lengths in row order as $(\cos\alpha,\sin\beta,\sin\alpha,\cos\beta)$ with both angles in $[0,\pi/2]$. Both bounds are attained together. Use the resulting two by two matrix divided by $\sqrt5$ for guess zero and its four conjugates by the fivefold rotation for the other guesses. In the sum of the five products $K_j^\dagger K_j$ the off-diagonal entries cancel and the diagonal is $(1,1)$.

Put $\gamma=\alpha+\beta$, $c=\cos\gamma$ and $\delta=\alpha-\beta$. Then
$$
 G\le(1+2g\sin\gamma)/5,\qquad
 F\le\frac12+\frac c5+
 \left(\frac15+\frac c{10}\right)\cos\delta-\frac g2\sin\gamma\sin\delta .
$$
Maximizing the last two terms gives the boundary
$$
 G(c)=\frac{1+2g\sqrt{1-c^2}}5,\qquad
 F(c)=\frac12+\frac c5+\frac{\sqrt{9+4c-4c^2}}{10},\qquad 0\le c\le1 .
$$
For $c\ge0$ the maximizing angle has $\tan(-\delta)=g\sin\gamma/(2/5+g^2c)$ and $0\le-\delta\le\gamma$ since $(g-g^2)c\le2/5$. Hence the two required angles exist. Negative $c$ cannot improve the bound. Replacing it by $|c|$ preserves the guess bound and increases the fidelity bound. On $[0,1]$ the fidelity increases and the guess probability decreases. With a repeat error budget $d\le1/5$ solve $F(c)=1-d$ to obtain
$$
 c=(3-5d-\sqrt{1+20d-25d^2})/2 .
$$
For larger budgets the optimum remains $G(0)$. These are limits on a proposed description. The attaining instruments are mathematical controls. The repair did not run them.

## What the actual repeats allow

Apply this derived bound to the [existing simultaneous error limits](REPEATS.md), with $d=1-40^{-1/n}$ for $n$ repeats without a flip. In the independent preparation model the acute and obtuse guess probabilities are at most **0.20729** and **0.21183** respectively at the same joint 95 percent coverage. These are consequences of the earlier intervals, without a new sample or a new confidence claim. They apply to the mean over the sampled preparation model in each class. They do not bound every individual author's instrument separately.

The [tests](test_memory.py) evaluate the five instruments on the complex state vectors directly. At selected interior points they also bound $G+\lambda F$ independently. For $\rho_j=\psi_j\psi_j^\dagger$ the reward of guess $j$ on its input-first Choi matrix is
$$
 R_j=\rho_j^T\otimes I/5+\lambda\sum_k\rho_k^T\otimes\rho_k/5 .
$$
If $Y\otimes I-R_j$ is positive semidefinite for every $j$, the total reward is at most $\operatorname{tr}Y$ by trace preservation. The numerical checks compare this upper bound with the attained value. The proof above covers the whole interval.

A running clock or a propagating field could still involve joint records, a different retained variable or a changed response. The restriction here concerns what can be learned and preserved at one specified cut in the ordinary three-question experiment.
