# Order of limits for the persistent receiver

This is a local linear response calculation for the [specified comparison](NOTE.md). The order matters because the source can split degeneracies, the material has resonant lines and an arbitrary fixed exposure need not decouple from radiating exits.

## What the retarded term does to a subsequent experiment

Take the regular plane with the blank and source schedule of the [front proof](../../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md). A and B are compact neutral groups. Use an initial product of the material amplitudes with the joint minimum field on each pair of words and the transverse vacuum. Differentiate in the source rate at zero first. B opens at the common late comparison $T$. Start with a **fixed finite number** of further field comparisons at B. The incoming pilot is prepared locally and cannot affect A in time to return. Subsequent source appointments cannot affect B during this interval once $R$ is large. The comparison is against zero rate with the same source stocks.

Consider any pair of B histories contributing to an outgoing material probability or current, with initial sector labels $i,j$ and the same final word. Write $k_t$ for the ket's net oriented electric write minus the bra's at relative time $t$. This includes any writes in the final comparison. The total dual first moment of these differences is $\pm p(i-j)b$ with $p=4$. Indeed the endpoint difference fixes the divergence of their sum. Two finite writes with the same divergence differ by cycles, each of which has zero first moment on this planar chart. The two reference sector moves have identical charge and parallel orientation. No assumption about the intermediate hops is needed.

For a source insertion at $l$ on a charged bond of dual direction $a$, let
$$
 Z=p\sum_t H(a,k_t;T+t-l)
$$
with the [signed kernel and restored longitudinal phase](../../../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). The factor is linear in each write, including its charge. Only the two charged source moves can enter the signed change. The source amplitudes are real, and the initial source words at either end have the same isolated price. A drive with no return to the opening cannot appear at first order.

For clarity, label the two source orders by 0 and 1. Let $X_r(w)$ be their longitudinal interaction prices per comparison with B word $w$, $\bar X=(X_0+X_1)/2$, and
$$
 \alpha_{ij}=\tfrac12[(X_0-X_1)(i)+(X_0-X_1)(j)].
$$
The opening prices depend only on charge sectors. The ket and bra multiply the isolated path product by a phase $e^{i\beta}$ from the accumulated difference of $\bar X$ prices. Before B opens the two words are fixed, and afterwards only finitely many comparisons occur. Hence $\beta=O(R^{-1})$. In the source commutator, changing the side of the insertion reverses the retarded phase. To see the longitudinal part, sum the difference of $X_0-X_1$ on the two histories from the insertion until the common exit. It telescopes into the charge changes at $T+t$, each weighted by its lag $T+t-l$. This is precisely the linear restoration term in $Z$. The common source phase is $l\alpha_{ij}$. Summing the two source directions, the factor multiplying the isolated overlap is, in one ordering convention,
$$
 -2\Delta D_e e^{i\beta}\sin(\operatorname{Im}Z)
 \left[\sinh(\operatorname{Re}Z)\cos(l\alpha_{ij})
       +i\cosh(\operatorname{Re}Z)\sin(l\alpha_{ij})\right].
$$
Here $\Delta D_e$ is the measured signed work on that source edge. Reversing bra and ket conjugates the factor. The [three-contact calculation](../dynamic/NOTE.md#how-the-same-source-changes-the-current) has the same two terms. Keep the imaginary term here since the mean B charge of a pair can have a dipole.

Sum with the smooth drive weights. For the first term the leading contribution comes from $\operatorname{Im}(Z^2)/2$. Bounded time shifts multiply the low-frequency symbol by $1+O(|k|)$ and do not change the leading term. The [positive-frequency estimates](../LIMIT.md) apply to the finite sums of translated writes. In particular the integrated square for unit bonds is $\pi K^2(a\cdot N)^2(b\cdot N)^2/(2cR)$. Replacing $\cos(l\alpha_{ij})$ by one gives lower order since the neutral cross price is $O(R^{-2})$. The average over the six source directions supplies $1/2$.

In the second term $l\alpha_{ij}=O(R^{-1})$. The smooth sum of $\operatorname{Im}\sinh Z$ is bounded. For the linear term use the same causal cutoff as in the front proof. The transverse multiplier is $O(1/|k|)$ in two dimensions, and the smooth sum gives $O(R)(1+R|k|)^{-m}$ for arbitrarily large $m$. The longitudinal term is $O(R^{-1})$ on each of $O(R)$ slots. For the cubic and higher remainder the uniform $O(R^{-1/2})$ bound on $Z$ suffices. These estimates still hold with $R\sin(l\alpha_{ij})$ in the smooth weight. The leading linear sum depends only on the first moment of $\sum_t k_t$, since each bounded shift produces a factor $O(|k|)$ in the transverse difference and a lower-order longitudinal term. Thus this part gives an imaginary antisymmetric correction depending only on the initial sectors. It is independent of subsequent paths and bounded after multiplication by $R$. Multiplying either summed part by $e^{i\beta}$ affects only lower orders.

Consequently, to leading order **for these response functionals**, the input matrix $\rho$ at B can be varied by
$$
 R\,\delta\rho=-\eta(b\cdot N)^2[Q,[Q,\rho]]+iL_R+o(1)
$$
on the real ground opening. Here $L_R$ is bounded real antisymmetric on the uniform sectors. This identity specifies a representation of derivatives of comparisons. It does not say the microscopic reduced matter matrix after tracing the field has changed this way. The unobserved field still participates in every dressed comparison.

One can first expand each finite receiver exposure into its convergent series of local swaps and diagonal terms. There are at most 48 nontrivial contacts per word of the isolated receiver at any step because it has sixteen non-background labels. Their number bounds the absolute operator path sum exponentially in the fixed total exposure. At a fixed order the path support is bounded. To justify removing the truncation, terms of total order above $\log R$ cost less than any inverse power of $R$ by the factorial bound, even after the $O(R)$ source sum and a pilot derivative. At lower orders $m$ the offsets and the lengths of charge paths are $O(1+m)$ and all endpoints remain separated by at least $R/2$. The uniform single-kernel bound gives $|Z|=O((1+m)R^{-1/2})$. The smooth quadratic sum is bounded by $O((1+m)^2/R)$ by positive-frequency localization and the absolute longitudinal bounds. The degree-four and higher even remainder costs at most $O((1+m)^4/R)$ by the uniform bound. The linear term above costs $O(1+m)$ before its $O(1/R)$ phase factor. Cross prices have polynomial bounds in $m$ from the finite neutral paths. Thus the rescaled terms have polynomial majorants times the summable path weights. This permits the large-range inference for a fixed subsequent experiment. No uniform-in-duration approximation is asserted.

## Weak meetings at a constant rate

Now let each exposure be $g$ and take $g\downarrow0$ for bounded elapsed exchange time $t=g\,n$ after B opens. The regular plane was taken first. The [weak-contact proof](../../../../../row_26/vacuum_release/retarded/clock_pair/shield/band/NOTE.md#which-alternatives-survive-one-field-step-between-weak-contacts) gives the projected generator on the 90 opening words. Every one-swap exit either has a different vacuum phase or lies in a radiation sector without an atom at the opening phase. The proof by Cesàro means and short blocks applies columnwise to the input variation above. Real and imaginary parts may be treated separately by polarization.

For a pilot of angular frequency $g\nu$ per field comparison the incident phase varies by $O(g)$ per step. On each vanishing-duration block freeze it at its initial value. The generator error summed over a bounded interval tends to zero by the same telescoping estimate. The pilot derivative follows by expanding once in the bounded derivative of the swap phases, or by uniform convergence on a small complex disk of amplitudes with the exponential norm bound. A plane pilot has wave number $O(g)$ at this frequency. Its variation within the finite opening therefore disappears. Only the participating charged hops enter the projected current. At a given slot the current divided by $g$ is the phase derivative of the generator with opposite sign, through $O(g)$ in operator norm. The derivative is bounded since every elementary hop carries a bounded write. This avoids taking a derivative of a limiting position curve.

Let $U$ be the oriented integrated electric pilot on the active seam and $y=pU/\kappa$. The projected generator becomes $H(y)=e^{iyQ}He^{-iyQ}$ on the three colour-uniform sectors. This subspace is invariant under both $H$ and $Q$. The [replay](response.py) verifies the restriction of all 90 columns. Take the uniform average over pilot start delays in exchange time on $[0,L]$, then $L\to\infty$. This extracts the stationary part without changing either stock during a trial. Since $H$ is real with three distinct eigenvalues here, an imaginary antisymmetric matrix has zero diagonal in its energy basis. All such terms disappear, including any subsequential limit of $iL_R$. If a larger component is used, retain the entire equal-energy blocks. Their imaginary antisymmetric parts also drop out of the scalar response because its equal-energy contractions are with real symmetric matrices $P_i Q P_j Q P_i$.

In the low, middle, high basis the diagonal of $-[Q,[Q,|{\rm low}\rangle\langle{\rm low}|]]$ is $(-2a,2a,0)$. This gives the transfer in the comparison. The waiting average is an operation on the measured response, not a proof that an individual receiver relaxes to a new thermal distribution.

## A static gradient cancels, an oscillatory one has a response

In the frame rotating by $e^{-iyQ}$ the Hamiltonian is $H+\dot y Q$. The current is $p\,d\langle Q\rangle/dt$ per exposure. A constant gradient has no stationary current. An incident factor $e^{(\xi-i\nu)t}$ with $\xi>0$ selects the retarded response. First send the finite preparation interval to infinity at fixed $\xi$, then $\xi\downarrow0$ away from transition frequencies. The finite matrix commutator equation gives
$$
 \delta\langle Q\rangle=-\Pi(\nu)\dot y,\qquad
 \Pi(\nu)=2\sum_{i<j}
 (p_i-p_j)|Q_{ij}|^2\frac{E_j-E_i}{(E_j-E_i)^2-\nu^2}.
$$
Here $p_i$ denotes an energy weight. This follows by solving each off-diagonal equation with denominator $\xi-i\nu+i(E_i-E_j)$ and adding the reverse pair. The current per comparison divided by $U$ is $g p^2\nu^2\Pi/\kappa$. Inserting the preceding weight transfer gives exactly the function $C(\nu)$ in the [results](NOTE.md#the-second-line-matters). The two-level control has gap $F$, squared dipole $1/4$ and transfer $(-1/2,1/2)$. It gives the opposite sign without changing the remote source.

Finally average uniformly over receiver orientations. The squared normalized transverse link amplitude approaches $(b\cdot n)^2/\gamma$. The orientation mean of $(b\cdot n)^2(b\cdot N)^2$ is $[1+2(n\cdot N)^2]/8$. In the field recurrence the extra term is $hJ$ and the free frequency is $g\nu$. The fractional index derivative multiplies $J/U$ by $h/(2g\nu\sin(g\nu))$. These factors give the stated limit of $gR$ times the index derivative. Differentiating the leading dispersive slowness gives the group coefficient. This last operation concerns the limiting local susceptibility. It does not justify interchanging a pulse-duration limit with the separation limit or a finite-rate measurement.
