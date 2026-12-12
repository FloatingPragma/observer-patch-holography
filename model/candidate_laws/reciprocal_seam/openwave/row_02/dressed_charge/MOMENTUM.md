# Can opposite phase plates deliver different conserved momenta?

Observer 10 and the receivers on the [charged release](release.py) use the parity of the minimum number of enrolled links from 10. Assign distances on the full enrolled graph, then restrict the plate to the active sites. Let $X$ project onto one parity bank, including every field occupation there. On matched copies of one accepted preparation the plates apply $D_{\pm q}=I+(e^{\pm iq}-1)X$. Compare the same outcome bin $B$, including losses in the outcome law. Here $0\le B\le I$.

**On a simple stationary line the two plate signs give identical distributions for every conserved momentum.** Suppose the full release generator $H$ has normalized simple ground line $g$ of energy $E_0$. Write $\Delta_B$ for the plus probability minus the minus probability. For any input $\rho$ the plate algebra gives

$$
\Delta_B(\rho)=-4\sin q\,\operatorname{Im}\operatorname{Tr}(\rho B X).
$$

If the bin is conserved under the full flow, $e^{itH} B e^{-itH}=B$ for every $t$, then $Bg=\langle B\rangle_g g$. The imaginary part vanishes. This applies to every spectral bin of a strongly conserved momentum, even an unbounded one. Conservation only at integer clock records can admit aliases of $E_0$ and requires a separate check.

## How much asymmetry can line leakage explain?

Suppose the [filter](clock.py) guarantees $\langle g|\rho|g\rangle\ge 1-\epsilon$ before either plate. The trace distance to the line is at most $\sqrt{\epsilon}$, by convexity and the pure-state distance formula. Let $M=i[B,X]$. In the two banks $M$ contains only the off-diagonal block of $B$ and its adjoint, up to phases. That block has norm at most $\|B-I/2\|\le1/2$, so $I/2+M$ is an effect. Since $\Delta_B=2\sin q\,\langle M\rangle$, the two sign distributions of any conserved observable have total variation at most $2|\sin q|\sqrt{\epsilon}$. For a signed score in $[-1,1]$ double this bound on the difference of the means.

For $\epsilon\le1/2$ one can replace $\sqrt{\epsilon}$ by $\sqrt{\epsilon(1-\epsilon)}$ for conserved bins. The effect $I/2+M$ has probability $1/2$ on the line. If its accepted probability is $p$, then $1-\epsilon\le(\sqrt{p/2}+\sqrt{(1-p)/2})^2$. For a pure input this follows by inserting the two effects in its overlap with $g$ and applying Cauchy–Schwarz to each. Concavity of the right side gives the mixed case. Solving yields the stated refinement.

For an approximately conserved bin take a gap lower bound $\delta>0$ above $g$ and require $Bg$ in the domain of $H$. The orthogonal part of $Bg$ has norm at most $\|(H-E_0)Bg\|/\delta=\|[H,B]g\|/\delta$. Only that part and the centered vector $(X-\langle X\rangle_g)g$ enter the imaginary part. Thus

$$
|\Delta_B(\rho)|\le 4|\sin q|\,\sqrt{p_X(1-p_X)}
\ \frac{\|[H,B]g\|}{\delta}+2|\sin q|\sqrt{\epsilon},
\qquad p_X=\langle X\rangle_g .
$$

An odd local current exceeding the leakage allowance distinguishes a changing current from a conserved impulse on these preparations. A positive velocity response alone cannot identify the momentum in a rest-energy formula. The conclusion concerns this binary plate on a simple stationary line. A moving source, a degenerate line or an apparatus that takes up a separate impulse needs its own comparison.

## Momentum conserved only between whole records

The weaker condition $[B,\exp(-ihH)]=0$ allows a nonzero sign contrast on a simple ground line. Yet $Bg$ must belong to the same eigenspace of the step as $g$. Its component perpendicular to $g$ can only have energies at least $2\pi/h$ above $E_0$. Write $\Pi$ for the projector onto those aliases. Then $\|\Pi Bg\|\le\sqrt{\langle B^2\rangle_g-\langle B\rangle_g^2}\le1/2$. Provided $Xg$ is in the domain of $H$, the spectral bound gives $\|\Pi Xg\|\le h\|[H,X]g\|/(2\pi)$. Consequently every such bin on the accepted copies satisfies

$$
|\Delta_B(\rho)|\le |\sin q|\left(2\sqrt\epsilon +\frac{h}{\pi}\|[H,X]g\|\right).
$$

On the [base release](weigh.json) the address projector preserves the field energy domain. Only the exchanges across the bank cut enter $[H,X]$. At most three links of norm $1/2$ each meet a position, so the block row and column sums bound the norm by $3/2$. At $h=1/3$ and $q=\pi/2$ the bin bound is **0.15940** rounded upward, including the filter allowance. The current distributions have total variation at least **0.52845**. Thus even a reading conserved only at these record times, followed by any common processing of its outcomes, cannot give this current contrast. An independent controller or readout that also learns the sign falls outside that comparison.

The current comparison admits a local score with the same bound. Partition the crossing links into three matchings. To see existence, pad the smaller parity bank with unused seats and join missing degrees across banks with dummy links, allowing parallel copies. In the resulting regular bipartite graph every subset of one bank has at least as many neighbours as seats by counting links. Hall's theorem gives a perfect matching. Remove it and repeat, then discard the dummy links. Select one matching uniformly on each copy. Read its dressed exchange quadratures oriented toward the odd bank, scoring the occupied pair's sign times $3/2$ or zero if unmatched. The mean is the sum of the cut current terms. A signed half-difference of at least $0.79268$ thus implies total variation at least $0.79268/(3/2)>0.52845$ for these score records.

The [finite check](test_momentum.py) uses a symmetric exchange dimer coupled by a displacement to an eight-level oscillator. A coherent admixture saturates the refined conserved-bin bound. A nearly conserved detector checks the gap factor and the sign. This fixture checks the inequalities independently of the source identification.
