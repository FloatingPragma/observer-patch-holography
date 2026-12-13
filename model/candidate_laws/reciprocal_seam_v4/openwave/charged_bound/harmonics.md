# Can a conserved sweep comparison diagnose binding?

**Twelve complex sweep comparisons cannot do so on their own.** A separated preparation has exactly the same twelve readings as the moving quartet. Yet its four charges remain at least 316 links apart through the entire test. Even a pure preparation with symmetric positive names can give these answers. The [launch price](sweep.md) distinguishes the preparations immediately.

[Calculation](harmonics.py) · [Readings and mixture](harmonics.json) · [Direct trajectory check](test_harmonics.py) · [Registered operation](../../SPEC.md#the-local-comparison)

## An invariant with a calibrated reference

Use the [same launch on the 2,049-holder guide](README.md#a-measurement-on-the-guide). Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. All contacts remain enrolled, exterior zero, link reports the signed prefixes in thirds. The central launch holder 1375516533 has index 1025. The guide and priority order are archived. These are simulated comparisons on supplied inputs.

Let U be one seven-count sweep, measured from the same phase of the registered priority order on the matched continuing records of all holders. Use a coherent reference comparing k sweeps to holding the entire input for the same number of matched counts. On separate copies select two reference phases with plus probabilities

    (1 + Re mₖ)/2,    (1 + Im mₖ)/2,     mₖ = ⟨Uᵏ⟩.

These comparisons require a supplied coherent routing operation with its phase calibrated and no residual copy of the selected branch. Their purpose is to grant the detector the full complex answer. Shifting both launches by an earlier common number of complete sweeps leaves mₖ unchanged since powers of U commute. Thus every polynomial in U and its inverse up to delay twelve has a conserved mean accessible from these readings. The result below concerns everything inferable solely from their joint list. It does not concern every invariant or spatially resolved probe.

| Prepared launch | Re m₁ | Im m₁ | Re m₁₂ | Im m₁₂ | Re m₁₃ |
|---|---:|---:|---:|---:|---:|
| Moving quartet | .142912 | −.790362 | −.209821 | −.116594 | −.137685 |
| Separated mixture | .142912 | −.790362 | −.209821 | −.116594 | −.090385 |

The step-13 real plus probabilities differ by about .02365. An absolute error below .01 on each plus probability suffices to distinguish this particular mixture. The thirteenth delay was omitted in solving the equations. It is an exploratory control. A different separated preparation might also match that delay.

## How to make the separated comparison

Put charges (+1,−3,+1,+1) in thirds at indices (250,750,1250,1750) in order. Use equal amplitudes on the six positive assignments. Denote this sharp source by φ. Its holders are listed in the [receipt](harmonics.json). Add coherent alternatives Uᵗ φ with −32 ≤ t ≤ 32. Negative powers specify the launch amplitudes. They require no physical run backwards in an observer's history. The source is allowed to be distributed and coherently prepared across the guide.

No two groups can meet. Propagate the reachable intervals by the actual disjoint contacts, expanding each endpoint when its outward contact is active. The inverse uses reverse order. Through thirteen later sweeps every occupied location is confined to its own interval, including intermediate counts.

| Rank | Interval from the union of 32 reverse and 45 forward sweeps |
|---|---|
| First | 167–340 |
| Second | 659–834 |
| Third | 1156–1334 |
| Fourth | 1650–1841 |

After a negative power, subsequent forward visits first undo the inverse visits in order. This proves the same support statement for incomplete sweeps. The nearest gap between any two intervals is 316. Therefore every sharp outcome has zero probability of fitting in seven sites. The initial sum of link squares is at least 319 + 4·322 + 316 = 1923, so H₀ ≥ 1923/108, against less than .17805 for the central launch. This alternative is deliberately excluded by either the launch support or the low-price assumption in the [finite persistence result](sweep.md).

For x₀ < x₁ < x₂ < x₃ the electric cost is (−x₀−3x₁+3x₂+x₃)/108. The four isolated moves therefore see one-body slopes (−1,−3,+3,+1)/108. Until the cones meet the comparison factors into four one-body evolutions on each sharp colour order. Even 77 forward sweeps from φ keep these cones disjoint. The orbital overlaps rₙ = ⟨φ,Uⁿ φ⟩ through n = 77 equal products of the four return amplitudes. Negative indices give their complex conjugates. The test independently forms the full Gram matrix on t = −32 through 45 using forward and inverse trajectories, and checks the joint four-stock operation on an independent small interval.

## Matching a complete list of twelve delays

Choose trial amplitudes vⱼₜ = cos(πt/66) exp(2πijt/256) with j from the 25 indices in the receipt. Use the normalized preparations proportional to Σₜ vⱼₜ Uᵗ φ. The complex readings of each are

    Gₖ[t,u] = rₖ₊ᵤ₋ₜ,      mₖ(j) = (vⱼ† Gₖ vⱼ)/(vⱼ† G₀ vⱼ).

Form a square real matrix A with the normalization row and both parts of delays 1 through 12. The columns were selected after comparison with the moving π/8 launch. Solve A w = b where b gives the moving launch readings in the same order. All 25 weights are positive. The smallest exceeds .0004 before accounting for numerical errors. As a result there is an **exact** convex representation at the exact coefficients, with a margin described below. Matching the probabilities here is a control designed to test identifiability.

The mixture can even be replaced by one pure vector. On the unit circle form

    h(z) = Σⱼ wⱼ |Σₜ vⱼₜ zᵗ|² / (vⱼ† G₀ vⱼ).

This nonnegative Laurent polynomial of degree at most 64 factors as |f(z)|² with f an ordinary polynomial of degree at most 64. To see it, clear the negative powers using the actual degree. Roots away from the circle pair by reciprocal conjugation, and those on it have even multiplicity by nonnegativity. Take one member of each pair, half the on-circle roots and normalize the positive overall factor. A constant h is immediate. The pure vector U⁻³² f(U)φ has norm one and the same moments of every power of U as the mixture, by multiplication on the circle. It fits the same separated support. This existence argument grants coherent preparations extending over the whole guide.

## Numerical margins

The [direct calculation](harmonics.py) uses the normalized binary launch coefficients for the moving input and the stated column recipe. Treat the binary columns as fixed preparations. The code checks all scalar phases, including the four slopes, to 10⁻¹³ by interval evaluation. Use the [same floating arithmetic assumptions](sweep.md#checks-and-numerical-margins) as for the launch certificate. Up to 539 disjoint layers with at most 13 substeps each, a norm error allowance 10⁻¹² per substep gives less than 10⁻⁸ per normalized propagated vector. The product of four scalar return amplitudes can use the sharper two substeps per layer on each factor, so the same 10⁻⁸ entry allowance suffices. The compact target uses 91 layers and contracts only with its 2,860 launch entries.

Each column has one-norm below 45 and a normalization denominator above 26. A Gram error of 10⁻⁸ per entry therefore costs less than .000021 before division. Including numerator and denominator and rounding in the 65-term products, allow .000003 per real coordinate of A and b. The computed inverse has maximum absolute row sum below 6 and its residual against A below 10⁻¹¹. As 6·25·.000003 < .001, the exact inverse has row norm below 6.1. The exact right side minus the exact matrix applied to the computed probability weights has maximum component below .000007. The exact solution moves each weight by less than .000043, preserving positivity. The change in the thirteenth complex prediction arising from those weights and the same input errors is below .0011. Distinguishability of this specific contrast survives the numerical margins.

The code also perturbs the 24 target coordinates in the worst sign for each computed weight. A further perturbation of .00004 per coordinate still permits strictly positive weights, using the same inverse estimate and keeping normalization fixed. A change to the law, spectrum, preparation support, clock phase or detector requires checking its own margins.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.harmonics"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_harmonics"
~~~

This excludes interpreting the twelve invariant readings alone as evidence of a persistent bound source on this guide. Their compatibility with widely separated alternatives says nothing against the other compactness comparisons or the existence of matter under this law.
