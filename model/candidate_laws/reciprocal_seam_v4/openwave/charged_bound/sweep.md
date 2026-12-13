# What can the launch alone guarantee through twelve sweeps?

**A single launch comparison excludes complete separation at every one of the next 84 counts.** This holds for any preparation on the same thirteen sites with the same four tags whose measured mean price is at most .17805. The observers need no account of the work done during switching. Even arbitrary correlations with the three positive names are allowed.

[Calculation](sweep.py) · [Thresholds](sweep.json) · [Independent checks](test_sweep.py) · [Earlier three-count implication](pump.md) · [Registered operation](../../SPEC.md#the-local-comparison)

## What the observers measure

Use the [Level 202 preparation](README.md#a-measurement-on-the-guide), radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The guide digest is `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. Use centre index 1025, holder 1375516533. The archive supplies the guide and priorities. The preparation, matched continuing counts from release and calibrated signs on fresh copies are supplied for simulated follow-ups.

* Prepare exactly one each of tags 1, 2, 3 and 5 at distinct locations among indices 1019 through 1031. Each other holder reports a vacancy. Keep the signed prefix readings in thirds with zero exterior. Enrol all 2,048 contacts. Do not disconnect the exits.
* Compare the squared link readings and the signs of the complete local swaps including the writes. On fresh copies at release only, sum the mean squares C and the odd probabilities O. The mean price in phase units is H₀ = C/108 + (π/14) O. This is the average of the seven generator prices. The [moving π/8 release](split.json) gives .17804933 rounded up. No claim depends on that special launch being prepared exactly if the price bound and support hold.
* At any chosen terminal count t from 0 through 84, compare all terminal charge reports. Write Pₜ(w) for the probability that some w consecutive holders contain all four reports. Seven matched record counts make one priority sweep. Every holder counts waits. Use fresh copies at different stops, without reading positions in flight.

| Width w | Bound at every stop | Implied Pₜ(w) at H₀ ≤ .17805 |
|---:|---|---:|
| 7 | H₀ + .55 Pₜ(7) ≥ .1805 | > .00445 |
| 10 | H₀ + .08 Pₜ(10) ≥ .1890 | > .1368 |
| 13 | H₀ + .08 Pₜ(13) ≥ .1998 | > .2718 |

A separate test gives **Pₜ(7) = 0 implies H₀ ≥ .1830**. The weakest seven-holder bound occurs at count 72. If the measured launch price can be .001 higher, subtract .001 divided by the corresponding probability coefficient from each implied probability. An unverified support assumption cannot be covered by an error on the price alone.

The [direct seven-holder reading](joint.md) is much stronger for the nominated launch, with a minimum probability of .7110145. Its advantage depends on preparation. Keeping all sharp launch frequencies while changing the phase to π raises H₀ above 1.09 and reduces the direct probability to .00758 at count 84. Changing only the colour symmetry to alternating raises H₀ above .315 and gives .03971. The price can detect preparation differences that the sharp charge distribution misses. These are controls for the method, without a converse inference when the bound is silent.

## From one measured price to later answers

Let H be the Hermitian comparison for H₀ compressed to launch support. On site sets touching a launch endpoint the corresponding outward exchange contributes π/28 to its diagonal. The exterior participates in the later propagation. For each t let U embed the launch into the guide and apply the first t registered comparisons. U is an isometry. Let P project onto the compact terminal events for the chosen width.

Construct a real matrix W with few columns, and a number c, such that

    H ≥ c I − W W†.

Only W needs to travel down the guide. Put G = W†W and Q = (P U W)† (P U W). For a proposed price floor e < c and penalty a ≥ 0 set d = c−e. A sufficient small-matrix test is

    G − [a/(d+a)] Q ≤ d I.                                            (1)

Indeed, multiply U W by (d I + a P)⁻¹ᐟ² on the left. Its squared norm is at most one exactly when (1) holds, by the two eigenvalues of P. Hence (U W)(U W)† ≤ d I + a P. Pulling back by U gives H + a U† P U ≥ e I. The inequality extends to mixed inputs by averaging. For the zero-compactness test change the coefficient of Q to one. Then (I−P) U W has squared norm at most d. If P U ψ = 0 this bounds ‖W†ψ‖² by d for a normalized launch ψ, and H₀ ≥ e follows. A mixture with zero compact probability has each contributing vector in the same kernel.

This uses the launch price once. There is no substitution of a later price for the initial one. The [separate threshold](split.md) .182592 applies to any wholly separated preparation with vacant ends at the time of that reading. Here the .1830 bound applies to the **initial** price of a preparation on thirteen sites leading to complete separation later. The two domains differ.

## All colour assignments

For a fixed set of four positions and a fixed rank of the lower, the six ordered assignments of the three positive names form the permutation representation on six orderings. Adjacent positive swaps act by permuting ranks. The two scalar sectors are the constant and alternating assignments. The other four dimensions split into two copies of the plane of three real entries summing to zero. In an orthonormal basis B of this plane, an adjacent transposition i,i+1 has matrix I−z zᵀ, where z is the difference of those rows of B. For example, for tag ordering σ, the four columns of the remaining sector have entries

    Σᵢ B[σ(i),j] B[i,k] / √3,       j,k in {1,2}.

Summing over the six orderings gives orthonormal columns. Swapping two positive ranks acts on k while leaving the copy j unchanged. A vacancy hop or lower exchange preserves relative positive order. All prices, propagation and terminal projectors therefore have the same blocks, even for inputs coherent between blocks. This conclusion does not require the positive names to be measured separately at the end.

| Sector | Launch dimension per copy | c | Columns of W |
|---|---:|---:|---:|
| Symmetric | 2,860 | .2590 | 20 |
| Plane, twice | 5,720 | .2535 | 19 |
| Alternating | 2,860 | .2000 | 0 |

Use the approximate low eigenvectors of the launch comparison scaled by √(c+.0001−λ) as proposals for W. The verification accepts arbitrary columns satisfying the matrix tests. No eigenvector accuracy, orthogonality or absence of missed eigenvalues is presumed. The alternating sector already has H ≥ .20. The code caps the other trial floors at .20 before rounding. Plateau values .1998 reflect that cap. The widths, column counts and penalties were chosen after exploring the predictions. These bounds need no fit to the particular terminal readings.

## Checks and numerical margins

The release uses the same [ordered contact factors](bound.py). Four stocks can reach only indices 997 through 1056 in this window. The calculation removes only zero rows outside the exact cone of each matching. The [independent six-holder test](test_sweep.py) projects all 360 labelled words of the registered generator and its exponential onto every block and compares every column through three sweeps.

The matrix checks use binary64 with ordinary rounded scalar arithmetic and stable dot products. The bounds below assume a standard inner-product error at most γ₍₂₀ₙ₎ Σ |xᵢ yᵢ| for n real or complex terms, with γₖ = k·2⁻⁵³/(1−k·2⁻⁵³). The real Cholesky residual products need only γ₍₃ₙ₎. Subnormal contributions at this problem size are negligible relative to the rounding margins. This is a numerical certificate under these assumptions.

1. The code checks a triangular factor of H + W W† − (c+.00002) I, and factors of (1) with .00001 subtracted from d on the right. The largest absolute row sum of each computed residual is below 10⁻⁸, squared factor row norms below 4. For the largest real check n = 5720, rounding in the residual products costs less than 10⁻⁶ in row sum by Cauchy and the stated dot bound. The binary columns of W are the actual witness. Each column has norm below .5. Assembling W W† uses at most 20 terms per entry. The sparse H sums at most eight moving edges and diagonal terms per row. With the scalar bounds below these errors together are below 10⁻⁶ in row sum.
2. The pulse coefficients are checked to 10⁻¹⁴ against interval evaluations of the two-by-two rotations for every integer detuning numerator from −9 to 9, both positive exchanges and the diagonal electric phases through 531/108. The latter cover the whole reachable diameter 59. The same test checks π/4 and the plane basis. With at most 12 successive two-entry substeps and a phase per count, allowing 10⁻¹² in operator norm per substep including the arithmetic gives a propagated error below 2 × 10⁻⁹ per column through 84 counts. Each substep consists of disjoint two-entry blocks or scalar multipliers.
3. Each compact Gram entry uses fewer than 150,000 terms. By the stated dot bound and the column norm bounds, its dot error is below 10⁻⁹. Including propagation and assembly, even 10⁻⁸ per entry of (1) costs less than 10⁻⁶ in row sum for at most 20 columns. The checked positive margins exceed these errors. Bisection proposes e and only the final inequalities are used.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.sweep"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sweep"
~~~

The conclusion is finite protection against **zero** compact weight and quantitative lower bounds on that weight. It concerns a screened neutral quartet, includes every rearrangement of its constituents and permits its centre to move. It supplies no continuous trajectory, conserved breakup energy, identity of a proton or neutron, selected charge profile or absolute mass.
