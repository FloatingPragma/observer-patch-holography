# Six holders per trial suffice for a conserved switch reading

**Even all sets of five miss every nonconstant conserved first-order reading on a neighbourhood of the singlet reference.** Six per copy suffice for a conserved extension of each end's switch probability. Which six can vary between trials. This minimum concerns one cut. A sequence of readings on one copy is a different instrument.

[Exact coefficients](singlet_modes.json) · [Construction](singlet_modes.py) · [Checks](test_singlet_modes.py) · [Three-holder test](triple_conservation.md)

## 2a · What the observers compare

Use the [registered nine holders](nested_screen.md) on Level 202, radius 3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. These are simulated follow-ups with supplied singlet preparations, a repeated calendar and supplied detectors. Count continuing records including waits from before DG. Align contacts DG, GH, GI with BC, CD with BF, DE with AB. Repeat at the corresponding cut after any number of undisturbed sweeps. Use fresh copies. The three colours carry equal charge. Hold the exterior fixed and remove the common electric phase.

Let \(F\) be the sweep of eight turns \((I+iS)/(1+i)\) with \(S\) the active swap. G asks about GH then GI, B about BF then AB. In the [price experiment](price_noise.md) the switch effect for consecutive swaps \(X,Y\) is \(W=(2I-XY-YX)/4=3\Pi_{\rm mixed}/4\). The [entrance effect](triple_conservation.md) is \(F^\dagger WF\) since each end's external turn precedes its two internal turns. For each end define
\[
 W_*=\lim_{N\to\infty}\frac1N\sum_{j=0}^{N-1}F^{-j}WF^j
     =\sum_{\zeta}\Pi_\zeta W\Pi_\zeta
\]
using the sweep eigenspace projectors. The geometric series kills unequal eigenvalues in the mean. Thus \(0\le W_*\le3I/4\), it is conserved on **every** input, and on every steady input its expectation equals the actual switch probability. It is the unique conserved operator agreeing there. A conserved difference has blocks only within eigenspaces, and every vector in each block gives a steady test.

The following detector avoids a long time average. Pick a uniformly random triple A to omit. Its complement can pool independent informationally complete three-colour readings on each retained site with known relative bases, scoring their **joint** words by linear inversion. Alternatively supply a joint binary detector there with effects \((I\pm B_A/K)/2\) and score \(\pm K\). Retain every outcome. The latter error bound is \(2K\epsilon\) per mean for absolute error \(\epsilon\) on the pooled positive frequency. Both protocols can disturb the copy.

## The six-holder construction

Write \(V\) for the isometric inclusion of the 42 singlets. Let \(P_A\) average conjugation by permutations of the omitted triple and \(M=\sum_A P_A/84\). For a target \(H\), solve \(ML=H\). Use
\[
 B_A=\big[\operatorname{tr}_A(VV^\dagger)\big]^+
             \operatorname{tr}_A(VLV^\dagger)
\]
with inverse on the support and zero elsewhere. Its compression is \(P_A L\). Indeed the [singlet split](nested_screen.md) pairs colour dimensions \(10,8,1\) in fixed maximally entangled vectors. The triple multiplicities are \(1,2,1\) and the conjugate multiplicities on the six are \(5,16,5\). In a block of dimension \(d\) and omitted multiplicity \(m\), the first partial trace acts as \(m/d\). The second takes the trace over the omitted multiplicity and tensors it with \(I_d/d\). Their ratio therefore gives the permutation average when pulled back to the singlets. Hence \(\|B_A\|\le\|L\|\). The test constructs the 729-dimensional detector explicitly when omitting GHI.

**Existence for both switches.** Use a real orthonormal singlet basis. In three-colour words \(\alpha,\beta\), take
\[
 J_{\alpha\beta}=\varepsilon_{(\alpha_1,\beta_1),\ldots,(\alpha_9,\beta_9)}
\]
using the nine paired symbols. The form is nonzero and a singlet on both factors since \(\det(g\otimes I_3)=1\) for \(g\in SU(3)\). It is skew since transposing the symbol pairs swaps three pairs. Every site permutation acts by its sign on J. Normalize J to be orthogonal by irreducibility of the singlet under permutations (the \(3,3,3\) Specht representation). The test checks the form and sign directly. The antiunitary J times complex conjugation fixes each turn up to a factor \(i\), so fixes F, W and \(W_*\).

For any Hermitian H fixed by this antiunitary, \(HJ\) is skew. For \(X\in\ker M\), all \(P_A X=0\) since these are orthogonal projections. Thus every three-site **alternating** projection kills \(XJ\). In the permutation action by conjugation this leaves only Young diagrams with at most two rows. Indeed the joint kernel is invariant, and a polytabloid of any diagram with three or more rows alternates on the first three entries of its first column. Each surviving irreducible contains a vector fixed by permutations within the rows (average a polytabloid over these permutations, retaining the coefficient of its own tabloid). Every operator fixed in this way is symmetric under transpose. Splitting the nine singlet sites into those rows gives a multiplicity-free sum under the two permutation groups by Schur–Weyl duality. At a fixed number of sites each colour irrep has at most one conjugate diagram on the other side, and the real orthogonal block projections span the commutant. Their translates are symmetric too. Consequently \(XJ\) is symmetric, so \(H\perp\ker M\).

This proves existence with \(L=M^+H\). Since M is central it acts by a scalar on each permutation irrep. Wherever that scalar is nonzero some \(P_A\) fixes a unit vector there, giving a lower bound \(1/84\). Thus \(K=420\) suffices for either switch by \(\|L\|\le84\sqrt{42}\,(3/4)\). The numerical check compares the inversion on the complete sweep eigenbasis. The proof is independent of numerical eigenvector accuracy.

## Why five never suffice in this class

An affine score on separate copies from any combination of subsets of size at most five has an operator in the sum of those local spans. At a full-rank steady reference the differential of a differentiable score of these distributions has the same form. Conservation for all nearby inputs forces this operator to commute with F by testing all traceless Hermitian perturbations. Requiring conservation only on steady inputs imposes no such condition.

Partition the nine labels into three triples. Alternating conjugation on each triple kills every term on at most five sites. At least two omitted sites occur together, and their transposition fixes the term. Singlet compression preserves this cancellation. The [finite certificate](test_singlet_modes.py) sends \(i\) to \(10\bmod101\) and uses integer matrices for \(16F\). Powers 0 through 41 on one vector have rank 42, so the vector is cyclic and every commuting matrix is a polynomial of degree at most 41. Pairing those powers by trace with 52 alternated integer witnesses gives rank **41**. A nonzero minor modulo 101 is nonzero over the Gaussian integers. Thus only scalars survive. Nonzero stationary switch slopes make six necessary as well as sufficient.

## Held controls on the calibration

Compare the conserved nonnegative return scores
\[
 C_j=(F^j+F^{-j})/2,\qquad H_j=I-C_j=(I-F^j)^\dagger(I-F^j)/2 .
\]
These use the stated phase convention. The switch extension is independent of any common sweep phase. For \(C_1,C_3\) the [script](singlet_modes.py) verifies \(ML=C_j\) exactly by evaluating a polynomial in \(504M\) with integer matrices. This sum consists of 84 identities, seven copies of each transposition conjugation and all 168 three-cycle conjugations. It verifies \(\mathrm{tr}(L^8)<10^8\), permitting \(K=10\). Subtract the measured mean from one for \(H_j\).

| [Matched drive](matched_sources.md), high minus low at ±1/16 | Change in \(H_1\) | Change in \(H_3\) |
|---|---:|---:|
| Both | −.03970 | −.01721 |
| Opposite | −.01778 | −.04132 |
| GHI only | −.02470 | −.03371 |
| BFA only | −.00101 | +.06198 |

Absolute errors below .000025 per binary frequency suffice for the signs. These are required precisions. For \(Y_j=C_j-r_jI,\ r_j=\mathrm{tr}(C_j)/42\), the slopes along \(Y_j/42\) are \(r_i r_j-(r_{i+j}+r_{|i-j|})/2\) for \(H_i\). The response determinant at 1 and 3 exceeds .2. In a control, an extra DG swap breaks the first conservation identity.

Fitting just two steady directions can mislead. Positive combinations of \(H_2,H_5\) can match each end's \(-dw\) on \(Y_1,Y_3\), yet on \(Y_2\) the G prediction is −.1330 against +.000581. The [exact replay](singlet_modes.json) includes a stronger control. Add \(t\sum_j v_jY_j/42\) to the reference with \(|t|\le1/16\), using either of these vectors normalized by its absolute sum.

| \(v_1,v_2,v_3,v_4\) before normalization | G and B switch slopes | \(H_1,H_3\) slopes |
|---|---:|---:|
| 2766515, 72002320, 17128448, 0 | 0, 0 | −.07193, −.09688 |
| 1888025, −41045072, 0, 6373376 | 0, 0 | +.05365, −.00232 |

Every real cosine drive keeps **all 36 pair marginals** unchanged at every unprobed mark. It stays even under the antiunitary even after a prefix of the sweep, whereas swaps and the imaginary part of any three-cycle are odd. The rotation-invariant triple marginal is therefore determined by its remaining real cycle expectation together with the fixed pair means and normalization. At either end that real cycle commutes with all internal turns. The single external turn must restore its expectation because the drive repeats. Since the two displayed directions also leave both switch probabilities fixed, the **entire** end triples stay unchanged at every mark. Their span is the joint null within the four drives by the independent two-column switch test. This prediction concerns individual cuts. Feeding earlier results back into the release or scoring joint histories can distinguish more.

## Eight for the full class slope

Let \(\Sigma\) denote the three swaps within one end summed together. Write \(D=\ln2+(3/10)\ln3\), \(k=(3/10)\ln3\). The [class register](class_screen.md) gives, on **every** singlet,
\[
 Z=D\big(1/2+\langle\Sigma\rangle/6\big)+k w .
\]
Here \(w=\langle W\rangle\) at the same cut. Indeed \(w=3r/4\) for octet probability r, the symmetric probability is \((1-r)/2+\langle\Sigma\rangle/6\), and the mean class scores in those sectors are \((\ln2)/2+(3/8)\ln3\) and D respectively. The alternating sector scores zero. The [operator replay](test_class_screen.py) tests both log coefficients on all singlet columns. At the uniform triple the logical entropy derivative is \(-dZ\), **including directions changing the pairs**. For instance the steady tangent \((F-F^\dagger)/(84i)\) has zero trace, \(dw=0\), and \(d\langle\Sigma\rangle=84/672\) at G and \(136/672\) at B.

Requiring a conserved linear extension of this differential agreeing on every stationary tangent at the full-rank blank therefore fixes the operator \(D\Sigma_*/6+kW_*\) up to a scalar and the choice of entropy sign. The star denotes the same sweep average. Now even varying the omitted pair from trial to trial fails. Every term on at most seven sites has zero trace pairing with J since swapping two omitted sites fixes the term and negates J. This applies to \(W_*\) by the six-holder construction above. For \(\Sigma_*\) the pairing is **nonzero at both ends**.

The [certificate](test_singlet_modes.py) uses J before normalization in determinant coordinates, multiplying its bilinear form on the left by the inverse Gram matrix. With \(U=16F\), the system
\[
 \sum_{j=0}^{41}\mathrm{tr}(U^{i+j})a_j=\mathrm{tr}(U^i\Sigma),\qquad 0\le i\le41
\]
has rank 42 modulo 109 with the imaginary unit sent to 33. Its unique solution gives \(\Sigma_*=\sum_j a_j U^j\) since pinching preserves all these traces and the powers span the commutant. The two traces against J reduce to **1 and 101** respectively, so neither vanishes.

Eight fixed holders suffice. Omit any one site. In the singlet split its colour index pairs maximally with the conjugate three-dimensional index on the other eight. The whole 42-dimensional multiplicity register lies on those eight. A supplied joint measurement there, acting trivially on the conjugate colour index, can read the spectrum of either conserved operator. Within the singlet its spectral projectors commute with F. Thus this implementation permits a repeated identical answer after a full sweep and preserves every steady mixture since F has simple spectrum. This stronger measurement need not be available with local name detectors. In fact even the switch alone needs eight if the subset is **fixed**. For each omitted pair the test of the commutators of its swap with powers 0 through 41 has rank 41 modulo 101 using just the first five columns. A score confined to its complement and conserved on a neighbourhood is therefore scalar.

## 2b · What still needs a physical comparison

On steady directions with fixed pairs the conserved switch mean gives the [class entropy derivative](physical_balance.md) \(dS=-(3\ln3/10)d\langle W_*\rangle\). Conservation alone also admits the distinct returns in the table. The experiment supplies no physical identification of the six-holder score as a local stress, no action per proper second and no independently calibrated area at fixed volume. The [reference capacity test](blank_capacity.md) requires such a survey.

In particular the [finite capacity bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L95-L102) has exact reference probabilities \(d_i/27\) here. It separately needs \(\log d_i\) calibrated by proper area up to constant and volume terms. The [partition repair example](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L220-L264) cannot identify these individual labels by a bijection. Its product alphabet has size \(2^a3^b5^c\) and all probability ratios are powers of two. The class triple has thirteen logical entries, with dimensions 1 once at doublet count zero, 2 three times at count one, 1 and 3 each three times at count two, then 4 once and 2 twice at count three. It includes ratio three. Aggregation or another calibration requires a further comparison.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.singlet_modes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_singlet_modes"
~~~
