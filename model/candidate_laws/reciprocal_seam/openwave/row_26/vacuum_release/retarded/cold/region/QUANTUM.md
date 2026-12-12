# Does including the conjugate readings change the conclusion?

**The sign can change. The large-radius obstruction survives.** The [magnetic disk test](NOTE.md) concerns the uncertainty in a set of jointly readable numbers. The entropy of the corresponding quantum modes also depends on what the observers could read on other, identically prepared copies. On a seven-face calibration the first increases and the second decreases.

## A finite comparison

Take the [periodic calibration](../dual/NOTE.md#a-finite-check-using-only-the-counters) of side 12 with a single bond at zero. The disk centres are face zero. On one set of copies read the normalized magnetic values. On separate copies read conjugate quadratures, or sums of quadratures to get their symmetrized covariances by polarization. These are ideal linear measurements in the c5 oscillator model. The conjugates can require access to the whole chart. This is a test of the regional identification, with no claim of a physical apparatus measuring incompatible reports together.

In the [real mode notation](BOUND.md) write the magnetic ports as rows of $P=U\sqrt V$ restricted to the disk, with $U$ the eigenvectors. Use rows of $Q_0=U/(2\sqrt V)$ there for the conjugates. Replace $Q_0$ by $Q=(2P Q_0^\top)^{-1} Q_0$ so each commutator is $i$ on its own pair and zero across pairs. This inverse exists on a proper subset since the sole missing direction is constant. The blank blocks are $X=PP^\top$, $Y=QQ^\top$ with zero mixed covariance. The first changes are $2P\operatorname{Im}(A)P^\top$ and $-2Q\operatorname{Im}(A)Q^\top$. The opposite signs come from the quarter turn of a quadrature. The mixed block has zero coefficient in the entropy derivative at this blank.

The positive square roots $\nu_j$ of the eigenvalues of $XY$ give the blank thermal occupations $n_j=\nu_j-1/2$. The modular generator of a thermal mode has coefficient $\log(1+1/n_j)$ on its number operator. Thus the first variation requires only second moments, even when the perturbed law is non-Gaussian. The [calculation](quadratures.py) normalizes $X$ by a Cholesky factor and diagonalizes $Y$ in the dual coordinates. The [tests](test_quadratures.py) recover the derivative by independently differencing the Gaussian entropy in the same covariance direction and check the measured column of the magnetic change.

| Comparison on the seven faces | Magnetic entropy | Conjugate entropy | Quantum entropy | Trace norm ceiling |
|---|---:|---:|---:|---:|
| Impulse at lag 1 | 0.059190 | −0.065158 | −0.012315 | 0.074714 |
| Impulse at lag 9 | −0.021381 | 0.018611 | −0.005152 | 0.074714 |
| Smooth drive to 334 | 0.030547 | −0.039001 | −0.017027 | 0.066799 |
| Smooth drive to 392 | 0.030547 | −0.039001 | −0.017027 | 0.066801 |

[All three disk sizes](quadratures.json). Entries are first variations in nats per signed opening work and per impulse or rate. The two classical columns are separate marginal readings. Their sum is not the last entropy. The long waits here reuse a small periodic chart as a calibration, with many returns. The following bound controls the plane limit independently.

## Why the entropy derivative needs only those measurements

Fix finite period, horizon and receiving modes first. The two signed perturbations at $t$ and $-t$ are used for the derivative at zero. This is analytic continuation of the finite exposure unitaries if only one sign of drive is booked. In a purification the vectors are twice norm differentiable. Each finite sequence here is a finite superposition of bounded displacements of vacuum with smooth coefficients, and has uniformly bounded mean total mode occupation near zero. Purify any opening mixture using fixed labels. Let $\sigma_t$ denote the receiver restriction.

For a faithful thermal blank put $K=-\log\sigma_0$. Positivity of relative entropy gives $S(\sigma_t)-S(\sigma_0)\le\Delta\langle K\rangle_t$. To see that there is no first-order loss, the mean of the two restrictions differs from the blank by $O(t^2)$ in trace norm. Its entropy differs by $O(t^2\log(1/|t|))$ at fixed mode count. One direct proof truncates total occupation at $\lceil t^{-2}\rceil$. The tail probability is $O(t^2)$ by the energy bound. Pinching into the two sectors costs at most the binary entropy of that probability. A tail of weight $p$ contributes at most $p$ times the entropy of thermal modes of mean total occupation bounded by a constant divided by $p$. This is $O(p\log(1/p))$. The retained dimension grows at most polynomially in $1/|t|$, so the [finite entropy continuity inequality](https://arxiv.org/abs/quant-ph/0610146) gives the stated bound.

The entropy of the mean exceeds the mean of the two entropies by at most the entropy of the equal mixture of the two purifications, by data processing of the binary label. Their overlap has modulus $1-O(t^2)$, so the latter is also $O(t^2\log(1/|t|))$. The two nonnegative relative entropies therefore sum to $o(|t|)$, since the two modular changes cancel at first order. This proves the [first variation](https://arxiv.org/abs/1305.3182) for the finite experiment. Constants here need not be uniform in the number of modes.

## Bound for every fixed linear canonical receiver

Choose any finite canonical subsystem generated by linear quadratures of the transverse field alone. It can vary with radius, but hold the subsystem fixed under the source perturbation. By Gaussian normal form, use thermal modes $b_j$ at the blank on this subsystem. Omit means. In terms of annihilators of the full vacuum the modes with $n_j>0$ have form
$$
 b_j=\sqrt{1+n_j}\,a(f_j)+\sqrt{n_j}\,a^\dagger(g_j).
$$
The vectors in both lists together are orthonormal. This follows by evaluating the three blank moments $bb^\dagger,b^\dagger b,bb$ in thermal coordinates. See also [mode-wise Gaussian decomposition](https://arxiv.org/abs/quant-ph/0209026). A zero-occupation mode contributes no first derivative. Its occupation is $O(t^2)$ by positivity for both signs, hence so is its entropy up to a logarithm. Subadditivity and the entropy triangle inequality bound the effect of adjoining that mode by its own entropy.

Only vacuum to displaced-arm coherences enter the first derivative of the field restriction. A normally ordered $a^\dagger a$ has zero derivative since it kills the vacuum on both sides. The symmetric pair matrix $B=\delta\langle aa^\top\rangle$ is $A$ from [the magnetic bound](BOUND.md) up to phase and complex conjugation. Indeed $aa^\top$ on a coherent displacement returns its amplitude outer product. The vacuum overlap is already included in the measured signed work. Thus $\|B\|_1=\|A\|_1$ in trace norm. The thermal number change gives
$$
 |\delta S|\le
 \sum_j 2\sqrt{n_j(1+n_j)}\log(1+1/n_j)\,|B(f_j,g_j)|
 \le 2\sum_j |B(f_j,g_j)|\le\|A\|_1 .
$$
Here $B(f,g)=\delta\langle a(f)a(g)\rangle$. With $x=\tfrac12\log(1+1/n)$ the coefficient is $2x/\sinh x\le2$. For the last inequality complete the orthonormal family to a basis and transform $B$ by the corresponding unitary congruence. Pair each $f_j$ with $g_j$ using a swap matrix with a phase cancelling the phase of their entry. Symmetry supplies two equal contributions and the direct sum of swaps has operator norm one. Apply trace duality.

The positive-frequency bound now gives $O(1+\log N)$ for the quantum variation, uniformly in this class. With waits proportional to radius the paired quotient vanishes in the scaling limit. Two bonds with equal weights and rotations preserve the upper bound by linearity of the first derivative.

There is a limited extension if the observer algebra also contains the **entire** finite material register as a commuting tensor factor and its blank is a product with the transverse field in the chosen comparison. Then the blank modular generator adds. A first-order unitary perturbation of a product, traced over the field, changes the material marginal by a commutator with the field-averaged insertion. This gives zero material entropy derivative by cyclicity. The same statement holds on its occupied support, since leakage into a null space has weight $O(t^2)$ and pinching costs at most its binary entropy. These tensor and product assumptions require justification for a physical region with dressed exchanges. The argument does not cover a mixed material and field algebra without that structure, a moving boundary, repeated records, postselection, or a different reference. In particular it does not exclude the [history reading](../source/history/after/NOTE.md).

Run the calibration from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region
python3 -B -m "$m.quadratures" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region
~~~
