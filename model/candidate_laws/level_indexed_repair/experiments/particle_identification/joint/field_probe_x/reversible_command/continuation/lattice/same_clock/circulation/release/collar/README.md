# Does B refresh when the outside readings return?

**2a and 2b · [One release](../README.md).** At each payment from P to A, compare the last numbered doors used by A, B and C. Wait until A and C again give that same pair. **B repeats its door once in 21 starting positions.** Drawing from the measured distribution of B at fixed outside readings predicts nine repeats. The difference matters when using a conditional expectation in a proposed physical transfer.

## Two comparisons on the same books

Use the [21-trip result](../../../../../../../../../../../openRSI/community/path/README.md). Trips 25–45 contain every allowed triple once. For each starting triple, keep A and C fixed and weight the compatible B readings equally, including the initial reading. Average by B’s initial destination in the order A, collector, C. The resulting transition matrix is

$$
T=\begin{pmatrix}
7/18&7/18&4/18\\
7/27&13/27&7/27\\
4/18&7/18&7/18
\end{pmatrix}.
$$

The weights of the three starts are $(6,9,6)/21$. For any B reading $f$, the quadratic form of $T$ equals the mean square of $\mathbb E[f\mid A,C]$. Thus independent conditional draws supply a positive reversible transfer by construction.

Now use trips 46–66 as starts, following each through its first later match of A and C, by trip 87. On every one of twelve archived releases the normalized centred products are

| B reading | Conditional redraw | First return |
|---|---:|---:|
| $(-1,0,1)$ | $1/6$ | $-1/3$ |
| $(3,-4,3)$ | $5/54$ | $-5/9$ |

The cycle visits every member of a fixed exterior group once before repeating. Only one of the nine groups is a singleton. This explains the single repeat. An isolated relaxation at B with generator $c_B(I-P_B)$, where $P_B$ draws uniformly in a group of size $d$, gives return probability $1/d+(1-1/d)e^{-tc_B}\ge1/d$. Even a different nonnegative duration per group requires at least nine repeats in expectation. The archive is an exact census. It records intervening changes of the exterior.

**A check on the [four-reader gravity preparation](../../../../../../../../../../tidal_shape/reply_area/four/README.md).** Now compare the first return of A, C and D to their initial readings, allowing changes between the two events. Along the path U–B–W–D, U has three choices and W,D have eight compatible pairs. Only U and W both pointing to B force B's door, giving three singleton groups from D's three choices. Thus we predicted **3 repeats per 55**, against 24 from a redraw. On all twelve releases with 5,400 extra units the first returns from entrances 82–136 give exactly three, for either attachment of D. These are the same tours used to compare [reciprocal counts](../../../../../../../../../../../openRSI/switch/RECIPROCITY.md).

## Can a different sampling rule work?

**Phase-independent waits.** Test the [conditional generator form](../../../../../../../../../../../../../../paper/tex_fragments/DERIVATION_TECHNICAL_SUPPLEMENT_PORT.tex#L975-L998) on these three registers alone, $L=\sum_{i=A,B,C}c_i(I-P_i)$ with positive rates independent of the other readings. Any distribution of entrance skips common to all 21 starting triples gives a mixture of powers of the cycle shift. It commutes with that shift. If the transition were $\mathbb E[e^{-tL}]$ with a common duration law and positive chance of $t>0$, then $L$ would commute too. The Laplace average is strictly decreasing on nonnegative eigenvalues, so the eigenspaces coincide.

That would make the diagonal of $L$ constant. When all three last issues go to collectors, the three group sizes are $(3,3,3)$. Changing only A’s last door to B gives $(3,2,3)$. The diagonal $\sum c_i(1-1/d_i)$ changes by $c_B/6$. This excludes that generator even for a skip rule giving positive correlations.

**Accepting visits by current phase.** On a stationary continuation accept each visit independently with probability $p_i$ depending on the current triple. Remove never-accepted phases, leaving $m\ge2$. Write $S$ for their forward cycle and $D=\mathrm{diag}(p_i)$. The next accepted transition is $K=(I-S(I-D))^{-1}SD$, with equilibrium proportional to $p_i$. For every nonconstant real reading of the accepted phase, some covariance at lag 1 through $m-1$ is negative.

Indeed $\det(zI-K)$ is proportional to $z^m-\prod_i(p_i+(1-p_i)z)$ by the cyclic determinant. After division by $z-1$ the coefficients are strictly positive, being cumulative sums of the product coefficients. This quotient annihilates the centred subspace by Cayley–Hamilton and simplicity of the stationary eigenvalue. Its covariance sum vanishes despite a strictly positive constant term. This is a conditional theorem about repeated visits beyond the finite fuel supply.

Run `python3 -IBS check.py` to [verify](check.py) the measured comparisons, group sizes and all 108 door orders. The experiment supplies no physical redraw or independent duration. A clock using the previous path or additional records requires its own test. Allowing an arbitrary chosen target followed by waiting for that triple would simulate any transition table on a repeating cycle.
