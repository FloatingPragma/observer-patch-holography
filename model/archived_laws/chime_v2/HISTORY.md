# Maximum randomness on completed journals

**1 and 2a.** Every recipient keeps the validity bit V and one initial reading J, the total number of oscillator quanta before the load displacement. After delivery, compare the entire family of shared journals. For this comparison the optimizer can be proved without assuming a field spectrum. The [source proof](SOURCE.md) concerns states before recording. This is a distinct assertion about outputs.

## Why one sum suffices

Use a finite pass budget and the [finite instrument](CUTOFF.md). Every outcome, including an invalid start, a timeout, a bin in a tail or a reset, remains in the report space. Use ideal calibrated measurement apparatus for the preliminary tests and its public header. The ready tests apply to the work registers, excluding this apparatus. V is one if the ranks are distinct and all work registers pass their initial ready tests. Copy total occupation by adding each number into one initially zero counter, then read that counter sharply. An accumulator with $1+\lceil\log_2(1+n(d-1))\rceil$ bits including validity suffices for $n$ corners with $d$ levels each. Both the hot and the optimized preparation commute with these tests. The number is written even when V fails. [Announcement](audit_record.py) floods the total, rank masks and ready checks by neighbour exchanges. A collision or bad blank sets V to zero. Later choices of experiments and any reset operations use the same instruments for the reference and the candidate.

Let $\tau$ be the independent reference of [SOURCE](SOURCE.md), $c=\Pr_\tau(V=1)$, $Z_d(t)=\sum_{j=0}^{d-1}\exp(-tj)$ and $\beta=(\log 2)/2$. Here c is $H!/H^H$ times the independent ready probability for H homes. With $C=c^{-1}(Z_d(\beta)/Z_d(2\beta))^n$ the source minimizer satisfies

$$
\sigma=C\,1_{V=1}\exp(-\beta J)\,\tau .
$$

Choose the output reference by running the same protocol on the hot reference, including failures. Each block with fixed header is multiplied by a scalar under this change of source. Linearity preserves that scalar through every subsequent branch, including partial trace over quantum registers. Therefore every completed patch P retaining the header satisfies

$$
\sigma_P^{out}=C\,1_{V=1}\exp(-\beta J)\,\tau_P^{out}.
$$

Take the completed home journals and their joint record as a determining cover, with any positive weights. For any compatible competitor $\rho$ with V certain and $\mathbb E_\rho J\le n e_d$, where $e_d=1-d/(2^d-1)$, on each patch

$$
D(\rho_P\Vert\tau_P^{out})-D(\sigma_P^{out}\Vert\tau_P^{out})
= D(\rho_P\Vert\sigma_P^{out})+\beta(n e_d-\mathbb E_\rho J)\ge0 .
$$

Use the support of the reference for the subtraction. Outside that support the competitor has infinite cost. Equality on the cover determines the output uniquely. The same argument works for the ideal classical journals using conditional densities and finite mean number. This is [A3](../../../docs/BASIS.md#the-three-premises) relative to a specified, dynamically transported reference. The admissible competitors can freely change the pointer statistics within its support. The comparison supplies no independent reason for choosing that reference, energy budget or memory dynamics.

No erasure theorem follows. The [finite counterexample](CERTIFICATE.md) improves the divergence after discarding J. The assertion also does not cover arbitrary intermediate observers or identify optimizers under spatial refinement. A valid start occurs with certainty in the candidate. Its completed journals include the header even when an analyst uses only some columns. The [field calculation](MIXED.md) averages over J. At fixed J the Gaussian calculation need not hold.

## Sampling the actual joint record

The ideal simulation draws pointer records Y first and draws J conditional on them. This is a factorization of the joint law for the commuting initial thermal mixture. The physical ordering is the initial number measurement followed by all comparisons. An independent geometric draw after the fact would give incorrect correlations.

Fix the load history and the kick signs. The marginal pointer record is linear Gaussian with input variance $v=3/2$ on each quadrature. Write the centred record as $H R+\xi$ with input R and independent instrument noises. Use the causal innovations of [the reader](meters.py) to whiten the record into w and the input response H into U. Orthogonal edge combinations of pure noise cancel. Include the common mode in this calculation. In an eigenbasis of $U^TU$ let g be its eigenvalues and r the components of $U^Tw$. Then $0\le g\le 1/v$. Multiplying the initial thermal mass by $z^J$ gives total mass $(2-z)^{-n}$ and changes v to $(2+z)/(2(2-z))$. In whitened coordinates the new covariance is $I+(v_z-v)UU^T$. Taking the determinant and the Gaussian density ratio gives

$$
\log\mathbb E[z^J\mid Y]=\tfrac12\sum_i\left[-\log(2d_i)+(z-1)r_i^2/d_i\right],
\quad d_i=\tfrac12+(g_i-\tfrac12)(z-1).
$$

The calculation for positive real z extends analytically to the unit circle. Inverting on M roots of unity samples J modulo M. With M a power of two at least $8n+256$, the unconditional alias probability is bounded by $2^n(2/3)^M$ by evaluating the prior at $3/2$. This bound averages over histories. The tiny negative masses clipped in floating point and an independent hot-filter likelihood check at $z=\sqrt2$ are in [results](results.json). A separate sharp-position check compares the same algorithm with a Hermite expansion. These are numerical diagnostics.

## Termination and finite memory

The [stopping proof](../chime/SPHERE.md) gives a very loose uniform budget. With E edges, the chance of prescribed bits for H passes is $p=2^{-EH}$. Whenever unbalanced, at least one prescription gives a strict repair during that block. In H stages of K blocks apiece the chance of a timeout is at most $H(1-p)^K$ by conditional iteration and the union bound. K can be chosen finite for any requested tolerance. On timeout the partial journal is retained and marked. No claim of a deterministic finite bound on successful settlement follows. Actual stored spheres all settled. One can generate each bit when needed. The source tape is an equivalent finite description for any fixed budget. Only the local oscillator and instrument costs are counted in [CUTOFF](CUTOFF.md).

In the acquisition software a valid ready test is assumed and the rank test is executed. Passing a false ready flag exercises failure handling. It is not independent evidence for a blank-state preparation. The posterior generation of J uses terminal data, so its agreement with the sampler is a consistency check only. The witness reader omits J.
