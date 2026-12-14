# What survives when a third arm opens at observer 483?

**Four stops give a conserved exchange measurement on the junction.** The observers can infer the long-run mean active cost through count nine, without changing the release. In a pair of preparations all five first-sweep odd rates agree, yet the inferred costs differ by .54090 in summed odd units. On the same guide even the complete set of connected local measurements at a single stop cannot give this conserved quantity for every input.

[Release and decoder](junction.py) · [Probabilities and bounds](junction.json) · [Fixed coefficients](junction_weights.json) · [Tests](test_junction.py) · [Spectral bound](junction_gap.md) · [Positive sampling](junction_pool.md) · [One marker](junction_marker.md)

## 1 · Release the third contact

Use the [five-holder guide](shared_relays.md) on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the bridges and the order. For this simulated follow-up move the spectator colour from 288 to 482, reducing each outward flux by one on the bridge path from 288 to 482. The holders in order are **291, 290, 481, 483, 480, 482**. Each has charge +1 in thirds. Keep the lowers at 401 and 494 and hold the exterior fixed.

| Continuing count in each sweep | Contacts in detector order | Priorities | Outward fluxes |
|---|---|---|---|
| 1 | 481→483, 291→290 | 1, 21 | 3, 1 |
| 2 | 483→480, 290→481 | 2, 24 | −1, 2 |
| 3 | 483→482 | 3 | 5 |

The [registered schedule](../../SPEC.md#which-clock-and-which-order) respects priority at each shared participant. Each holder counts its own continuing records including waits. The counters are aligned at release. In this sector the electric price contributes one common phase. With the last arm parked the [path score](source_transport.md) commutes with the sweep. Opening only that contact breaks the identity. The test keeps the same six charges in both cases.

## 2a · Two instruments read the same action response

Let D be the sum of the five active odd probabilities in a sweep, each measured on a fresh copy just before that visit. Equivalently write D for the operator with that expectation. With p the odd projector, the contact turn is (I+i Swap)/(1+i). For the sweep U let R(X) = U† X U and let Π keep precisely the blocks between equal sweep eigenvalues. Then

    D∞ = ΠD = lim (D + RD + … + Rⁿ⁻¹D)/n.

This follows by summing a geometric series for every distinct phase difference. D∞ is positive and conserved. In radians the exchange part of the [action derivative](exposure.md) under one common fractional change of all exchange exposures is (π/2)D per sweep by the product rule. D∞ gives its long-run mean in odd units. If the electric exposure is varied as well its derivative is constant here. This definition requires no choice of a branch of the sweep logarithm.

At counts 0, 3, 6 and 9, use fresh copies to compare a permutation of the colours with no permutation. A coherent control and lossless routing by booked exchanges inside the chosen connected group are supplied detector operations. Measure the two quadratures on separate copies, including all misses. A signed match rate 2p−1 gives the real or imaginary part of ⟨P⟩ with the corresponding reference phase. The stops refer to the start of the analyser. Allow its duration separately. Use only permutations confined to connected groups of at most five holders.

The [calibration](junction_weights.json) lists real and imaginary integers in that order, divided by 10¹³. At each stop take the 294 permutations in increasing size of the smallest connecting subtree of their moved sites, then lexicographic order. Identity has size zero. Use (Pₐ v)(w) = v(w[a]) in zero-based holder order. Take the real part of the sum of the complex coefficients times the complex readings. The second instrument uses [one randomly chosen active sign](junction_pool.md) per copy with a longer wait. A [shorter one-sign comparison](tree_work.md) works on site pulses of a particular preparation.

| Colour word | First sweep, active odd probabilities | Four stops | Long sign comparison |
|---|---|---:|---:|
| 211323 | .5, .5, .5, .375, .375 | 1.7840856 | 1.7840856 |
| 312312 | .5, .5, .5, .375, .375 | 2.3249893 | 2.3249893 |
| 111222 | .5, 0, .25, .25, .125 | .8136336 | .8136336 |
| 221211 | .5, 0, .25, .25, .125 | 1.5879522 | 1.5879522 |

Each paired comparison has the same inventory. The deposited replay also moves the four-stop window forward by one, two and three sweeps. These are computed probabilities. At absolute probability error ε per quadrature the four-stop estimate costs at most 60ε in addition to the bound below, since the sum of the absolute real and imaginary coefficients is less than 30. Thus even .001 per probability would distinguish both pairs.

## An exact error bound on all inputs

Use the trace inner product on the span V of the 720 permutation operators. Its Gram matrix has entries 3 to the number of cycles of the relative permutation, by counting the fixed words. Numerical linear algebra in `calibrate()` finds the proposed detector X and an auxiliary operator Z. The independent check `certify()` uses integers and the Gram matrix on all 729 colour words, including off-diagonal readings. The two Hilbert–Schmidt residuals obey

    ‖RX−X‖ ≤ 5 × 10⁻¹¹,    ‖X + (R−I)Z − D‖ ≤ 6 × 10⁻¹¹.

The auxiliary Z is the `difference` array in the same permutation order including size six. Each contact pull doubles the denominator. The squared numerators in the receipt use denominators (10¹³ × 32⁴)² and (10¹³ × 32³)² respectively. By the [exact gap proof](junction_gap.md) the difference of the four-stop measurement from D∞ is at most **2.001 × 10⁻⁷** on every normalized input. A separate direct simulation uses all colour counts up to relabelling and checks the phase, signs and dephasing of the native release.

## Why the history matters

First consider inputs in V. A common rotation of all colours leaves their matrix representation unchanged. Tracing out a holder in a permutation deletes that site from its cycle, multiplying by three for a fixed point. Thus the entire marginal of each connected subset is determined by all permutation expectations inside it. These are complex coordinates with real and imaginary parts measurable separately. Let M be their operator span at a single stop. Consider the following dimensions with a limit k on the size of a connected detector.

| k | Permutations | dim M | Upper bounds on dim(M ∩ RM ∩ … ∩ RᵗM), t starting at 1 |
|---|---:|---:|---|
| 3 | 21 | 21 | 6, 1 |
| 4 | 74 | 70 | 19, 7, 1 |
| 5 | 294 | 246 | 119, 34, 8, 2 |

**Rank checks.** For a set of three, four, five or six sites the permutation span has dimension at most 6, 23, 103 or 513. Any permutation with a decreasing subsequence of four reduces to lexicographically earlier permutations by antisymmetrizing those four positions. Four distinct colours would be needed for that antisymmetrizer to survive. The test counts the remaining permutations and proves equality for three to five sites by Gram minors. For k = 4 the four connected sets of size four give independent antisymmetries, each containing a permutation moving all its own sites. For k = 5 omit one of the three leaves. The three five-site spans intersect pairwise on the four shared sites and jointly on the three shared sites by partial tracing. Hence their sum has dimension at most 3 × 103 − 3 × 23 + 6 = 246.

The replay uses Gaussian dyadic arithmetic reduced modulo 101 with i mapped to 10. A surviving minor certifies rank over the complex numbers. The local ranks reach the upper bounds above. Express each measurement in trace coordinates against the full list of permutations. To test whether its next t pulls stay local, eliminate the pivot columns of M from each pulled row and concatenate the residuals. The same pivots exist in characteristic zero. The rank of this concatenation is a lower bound on the number of independent constraints, proving the intersection bounds by invertibility of R. The identity survives. At k = 5 the sum of odd probabilities over **all fifteen pairs** also survives, since every pair fits a proper connected group and every exchange permutes the sum. This exhausts the two dimensions.

**Even nonlinear functions of the marginals.** Require a single real reading from those same marginal data, conserved after each sweep for every preparation. In the relative interior of the density matrices in V, it is constant along any change invisible to M, and by conservation along changes invisible to each pull. These directions together span the orthogonal complement of the intersection on Hermitian matrices. Any small displacement there splits into finitely many such changes. Subdivide the line segment between two positive definite inputs to keep all intermediate steps positive. The reading can therefore depend only on the surviving comparisons. A continuous reading extends to the boundary.

For either pair in the table, project the difference of the two launch density matrices orthogonally onto V. This preserves its zero trace, its zero all-pair difference and its nonzero D∞ difference, since those three operators lie in V. Add a sufficiently small multiple of this Hermitian direction to the maximally mixed input. This gives a witness in the interior itself. The exclusion applies to a universal conserved local reading even if the observer can also use colour frames. It leaves open other sectors, time histories, observables on disconnected groups, and detectors that already have joint access to all six sites.

**What comparing stops adds.** The span of M, RM, R²M and R³M for k = 5 has rank at least 511 by the same modular calculation. Two independent functionals on V vanish on every proper-subset history. Take traces against Z⊗⁶ for Z diagonal with entries (1,−1,0) or (1,1,−2). Each commutes with every exchange and has zero partial trace when any site is dropped. They give (8,0) and (216,36) on three disjoint swaps and two disjoint three-cycles respectively. Their representatives in V are their orthogonal projections. This gives the matching upper bound 513−2 = 511 for any number of stops. Consequently four stops span all later proper connected permutation readings. This proves sufficiency. The control on instantaneous data alone does not prove minimality of four stops.

## 2b · Limit of the inference

This is a conserved response to uniform exchange exposure. It requires measured correlations across copies of the preparation and has a [separate pulse test](tree_work.md). Its interpretation as a local density of physical stress is especially delicate at a branch. A proper time and strain calibration, accounting for controller work and momentum, and the [independent area comparison](regional.md) remain open. A third enrolled contact has no automatic identification with a third spatial direction. The result gives neither a rest mass nor a reason by itself to change the law.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.junction"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_junction" "$p.test_junction_gap"
~~~
