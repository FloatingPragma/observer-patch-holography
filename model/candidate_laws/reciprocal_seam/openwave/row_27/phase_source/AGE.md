# Would the source switch still be readable at an unknown age?

**Any later yes-or-no reading has a probability contrast below 0.000051** if the preparation at 0 waits a uniformly random number of free field comparisons in a block of $2^{20}$ consecutive counts. The stations receive no independent record of this count. In the stationary average the contrast is exactly zero. The bound applies to the two signs of the [same compact neutral body](../../row_26/vacuum_release/composite/README.md) before a probe is introduced. It covers arbitrary subsequent fixed programs, including a release and a detector at another station.

This tests whether a phase switch alone labels an enduring source in that preparation. It says nothing about an already stationary body with different occupation probabilities. In particular an instrument knowing the age, an ongoing interaction during the wait, or a procedure which rephases the source can give different results.

## Operational test

Prepare the real positive or negative alternatives with the native exit writes on a blank c5 field. Enter no launch time in any detector input. Keep matter parked for a hidden count $t$ of c2 steps chosen independently of sign, then run one fixed comparison per prepared copy. The receiver may use any subsequent record, even a record bearing information about $t$ obtained from the body itself. Score the joint outcome, including any unsuccessful selection. A conditional probability on a rare postselection requires its own denominator. Neither an external synchronized clock that witnessed preparation nor a second copy with the same unknown count is included.

The calculation uses the [same Level 4 inputs and archive identity](README.md#one-measured-source-two-kinds-of-receiver). It is a bound for the declared c4 and c5 process, not a sample of a million ages. It applies to matched single-copy binary probabilities. Multiple independent repetitions can resolve small differences.

## Finite bound independent of the later detector

Choose the phase of the central word and its field vacuum as reference. At age $t$ write the two preparations as
$$
 (|0\rangle\pm\eta\sum_e |e,t\rangle)/\sqrt Z.
$$
Each exit has its own orthogonal material word. Within that word the electric write gives a coherent displacement with occupation means $\mu_j=d_{ej}^2$ in the [mode convention](measure.py). The longitudinal relative phase advances by $r=R/108$ with $R$ the unit edge resistance. The initial compact minimum vanishes on that edge. The relative phase per comparison of an occupation tuple $m$ therefore has magnitude before reduction modulo a turn
$$
 x=r+\sum_j m_j\theta_j,\qquad \cos\theta_j=1-\lambda_j/18 .
$$
All terms have the same sign. For uniform age over $N$ consecutive counts let $b_e$ be the average of $|e,t\rangle$. Expanding in the occupation basis gives exactly
$$
 \|b_e\|^2=\mathbb E\left|N^{-1}\sum_{t=0}^{N-1}e^{-itx}\right|^2 ,
$$
where the independent Poisson variables have means $\mu_j$. The initial index of the block changes only phases.

1. **Electric cost.** Send one unit through the two endpoint neighbourhoods, with $a$ on the direct edge. The remaining current uses the two other contacts at each end and then four further edges on each side. These four cuts are edge-disjoint on the trivalent graph with no triangles or squares. Squaring and summing costs at least $a^2+2(1/2+1/4)(1-a)^2\ge3/5$. The direct flow gives $R\le1$. Thus $1/180\le r\le1/108$.
2. **Radiation.** The sum of squared differences in each triangle of three adjacent face readings is at most three times their sum of squares. Each seam is counted twice over owner triangles, and each face $6A_f$ times. Hence $\lambda_j\le9$, so $0<\theta_j\le\pi/3$. The transverse projection of the unit write has squared norm $1-R$. With $\omega_j=3\sin\theta_j$, the mode normalization gives $\sum_j\mu_j\sin\theta_j=(1-R)/108$. Concavity of sine gives $\theta_j\le(5/4)\sin\theta_j$. Thus the mean of $S=\sum_j m_j\theta_j$ is at most $1/216$.
3. **Large rotations.** For each realization, sum products of angles over ordered choices of six distinct photons. When $S\ge6$, after $k$ choices at least $6-21k/20$ of the total angle remains. The sum is at least the product of these bounds for $k=0,\ldots,5$. Its expectation is $(\mathbb E S)^6$ by the Poisson factorial moments, including repeated modes. Consequently $\Pr(S\ge6)\le(1/216)^6/\prod_{k=0}^5(6-21k/20)<2.21\times10^{-17}$.
4. **The remaining rotations.** For $S<6$, the angle is at least $1/180$ from either endpoint of a turn. The mean geometric sum has modulus at most $1/(N\sin(1/360))<361/N$. On the tail use one. Call the resulting bound on $\|b_e\|$ the number $B_N$, the square root of $(361/N)^2$ plus the tail bound.
5. **Any later decision.** Averaging the difference of the two density operators cancels the identical diagonal and exit-exit terms. The two remaining eigenvalues are $\pm(2\eta/Z)\|\sum_e b_e\|$. Every subsequent yes-or-no effect lies between zero and identity, so the absolute probability difference is at most $(2\eta/Z)\sqrt6 B_N$. The sum of the six dark work contrasts is bounded separately by $(12\eta/Z)B_N$.

[Rational arithmetic](age.py) · [Checks](test_scatter.py)

| Age block size | Binary probability difference below | Absolute dark work difference below |
|---:|---:|---:|
| 1,048,576 | 0.000051 | 0.000125 |
| 4,294,967,296 | 0.0000000125 | 0.0000000305 |

For the [signed optical comparison](README.md#why-the-pilot-readings-suffice), shift the entire 12+12 program together after the wait. Its magnetic mean is unbounded as an operator, so use the six dark contrasts and the pilot formula directly. Taking absolute values before summing gives a bound of $1.49\times10^{-9}$ at the first block size, conditional on the rounded pilots. With no age randomization its value is $3.24791\times10^{-6}$.

Finally, $r$ is a nonzero rational and every $e^{i\theta_j}$ is algebraic. By the [phase separation argument](../../row_26/vacuum_release/band_drift/LIMIT.md#why-detuning-blocks-a-weak-hop), $e^{ix}\ne1$ at every occupation. Bounded convergence in the displayed Poisson expectation gives $b_e\to0$ in norm. This proves the stationary average without leaving a tail allowance. It does not infer convergence of individual histories.

Run from RER with `python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.age`.
