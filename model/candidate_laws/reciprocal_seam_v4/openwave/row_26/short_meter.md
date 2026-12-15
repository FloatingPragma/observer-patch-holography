# How many sweeps does a single holder need?

**A needs four, B five and C six** to turn a positive click rate into the mean action of any steady preparation. All holders use the same four-write sweep. Their optimal elapsed counts in this restricted experiment differ.

[Per-trial rates](short_meter.json) · [Meter](short_meter.py) · [Exact bounds and replay](test_short_meter.py) · [Longer measurement](branch_meter.md) · [Steady preparations](guide_balance.md)

## 2a · One receiver and one final yes or no

Use the [seven-holder apparatus](seven_flow.md) from `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups with equal charges, one colour 2 among six colours 1 and the exterior fixed at G. Start at local write five. A chosen holder swaps its colour into a fresh **colour 1** memory slot there and after each of d further sweeps. Each sweep counts four continuing writes including waits. A supplied coherent memory retains the alternatives. Test one positive effect on the stored one-mark subspace. Count every other result, including no mark stored, as a miss.

Use the [relative frequencies](edge_action.md) ωₖ of the unmonitored sweep F, starting at zero for the uniform quiet mode. Require one fixed gain Λ>0 such that Λ Pr(yes)=Σ pₖ ωₖ on all mixtures of its modes. The detector is designed using those known frequencies. This tests accessibility of the score. It does not establish its interpretation as a gravitational energy.

| Holder | Least d | Touches | Last write | Example Λ | Quiet click if slots dephased |
|---|---:|---:|---:|---:|---:|
| A, E, F, G | 4 | 5 | 21 | 28.6503 | .04998 |
| B, D | 5 | 6 | 25 | 262.1044 | .04120 |
| C | 6 | 7 | 29 | 57916.45 | .07856 |

The gains use trace normalization and are not optimized. The large C gain makes the shortest construction a poor precision instrument there. With exact gain, absolute probability error ε contributes Λε to the score error. In each coherent experiment the quiet click is exactly zero. The dephasing control keeps the same stored populations.

## Why the polynomial test accounts for extraction

At site a, write Oₘ=⟨a|Fᵐ and Yₘ=⟨a|[F(I−|a⟩⟨a|)]ᵐ. The second row includes every earlier removal. Splitting the unmonitored amplitude by its first visit gives O=L Y with Lᵢⱼ=(Fⁱ⁻ʲ)ₐₐ for i≥j and zero otherwise. L has unit diagonal. Therefore any positive matrix K on the unmonitored rows is implemented on the stored rows by L†K L/Λ with Λ=tr(L†K L). This is a valid binary measurement because the largest eigenvalue is bounded by the trace. The converse follows by invertibility. The replay also swaps the actual rows in a guide plus memory space.

For mode k put zₖ=exp(−iωₖ) and nₖ its mark probability at a. All nₖ are positive. Within each table row they agree, since the diagonal entries of the first three powers of F agree there and their real and imaginary Hermitian parts together with I span all seven mode projectors. Factor K as a Gram matrix. Its response divided by nₖ is a sum of squares of absolute values of polynomials of degree ≤d at zₖ. Quiet zero forces each polynomial to contain 1−z. Thus we need a vector polynomial Q of degree at most d−1 with

    ‖Q(zₖ)‖² = ωₖ / (nₖ |1−zₖ|²),       k=1,…,6.

This includes arbitrary rank of the final positive effect and sums of nonnegative scores. The bounds concern this temporal row space, exact quiet zero and these visits. Extra interactions, intermediate interventions beyond extraction, multiple holders or signed subtractions need separate tests.

## A · Four sweeps

Set x=cot(ω/2)=i(1+z)/(1−z). Then (1+x²)ᵈ⁻¹ ‖Q(z)‖² is a real polynomial of degree ≤2d−2 in x. Its required values are

    P(xₖ)=ωₖ (1+xₖ²)ᵈ/(4 nₖ).

For d=3 the x⁵ coefficient of the unique interpolant through the six values is below −1.27, whereas degree four requires zero. Indeed this coefficient is the sum of those six values divided individually by ∏ⱼ≠ₖ(xₖ−xⱼ). Its magnitude exceeds .024 times the sum of absolute terms. Even relative errors up to 2.4% in every nonzero response cannot close the gap.

For d=4 take the degree-five interpolant plus 32 ∏ₖ(x−xₖ). Write the resulting coefficients in ascending order p₀…p₆. Form a symmetric tridiagonal matrix M with diagonal p₀,p₂,p₄,p₆ and upper diagonal p₁/2,p₃/2,p₅/2. Its leading minors exceed 11, 1900, 177000 and 1530000. The [interval check](test_short_meter.py) uses the six isolated action roots and spectral projectors. Thus M is positive definite. For the four rows

    Rⱼ(z) = (1−z)⁴⁻ʲ [i(1+z)]ʲ / 8,      j=0,…,3,

the response R†M R is 4P(x)/(1+x²)⁴ on the circle. This realizes the target at every mode and vanishes at quiet.

## B and C · A closing polygon

On any d+1 nonquiet nodes I, the leading coefficient of the degree-d interpolant to Q must vanish. Therefore the vectors Q(zₖ)/∏ⱼ∈I,ⱼ≠ₖ(zₖ−zⱼ) must sum to zero. Their required lengths wₖ are fixed by the displayed squared norms.

* At B, d=4 fails on nodes 1,2,3,5,6. Length two exceeds the other four combined.
* At C, d=5 fails on all six. Length three exceeds the other five combined.

These gaps persist at respective relative errors of 7% and 71% on all nonzero click rates. For error e, the tests compare the longest side times √(1−e) to the sum of the others times √(1+e).

At B use all six nodes and d=5. Align sides 1,4,5,6 along the positive real axis. Their sum lies strictly between |w₂−w₃| and w₂+w₃. Choose complex numbers c₂,c₃ of the remaining lengths to close the triangle. Then

    Q(z)=Σₖ cₖ ∏ⱼ≠ₖ(z−zⱼ)

has degree at most four and the required magnitudes. At C use the same expression with c₃=−w₃ and every other cₖ=wₖ. Degree five is allowed there. These three constructions prove the stated minimum elapsed counts for steady inputs.

**Scope control.** The pulled-back operators in the replay fail to commute with F. Coherent superpositions can distinguish them from the spectral generator even where all diagonal responses agree. Matching the generator on every input would require rank six after a quiet null, hence at least seven temporal rows. A count is on the receiver's own record clock. It supplies neither proper seconds nor an area coefficient.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.short_meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_short_meter"
~~~
