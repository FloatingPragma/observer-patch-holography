# Can an observer use a change in modular gaps as a clock?

**At rest the best common rate has the right time dependence for homogeneous radiation. Its magnitude depends on which modes are kept.** Two individual gaps even change in opposite directions. Moving observers [exclude the instantaneous clock interpretation](boost_dial.md). The [compact pulse](compact_dial.md) tests a separate failure of spatial coverage.

[Calculation](modular_dial.py) · [Numbers](modular_dial.json) · [Independent checks](test_modular_dial.py) · [Finite identities](ModularDial.lean) · [Screen capacity](../row_28/screen_variance.md)

## 2a · A clock statistic available from terminal counts

Use the common vacuum of the [four scalar channels](current_ball.md) and [six Maxwell channels](strip_limit.md) as a supplied independent product. Displace one sector at a time. C counts a complete word on every launch. D compares its frequencies on fresh copies with no preparation label. The scalar test compares two sign-balanced mixtures. The electric test compares the untagged isotropic plateau with vacuum. The field apparatus, coherent preparations, angular limit and common clock remain assumptions. These are calculated expectations. The two fields have no demonstrated joint delivery by v4.

Fix a finite reference distribution p with full support. Let d be the contrast of right derivatives of the probabilities at drive t=0. For K=−log p let H=E[K], C₀=Var(K)>0 and s=Σ Kᵢdᵢ, the entropy derivative in nats. Log odds between pairs of counts give differences of uᵢ=−dᵢ/pᵢ. Fitting one fractional change to all the gaps with vacuum weights gives

    b = argmin_z E[(u−z(K−H))²] = −s/C₀.

Adding a constant to u has no effect. The [finite proof](ModularDial.lean) proves uniqueness and the identity given the hypotheses. Thus measuring b with these frequencies uses the very same linear statistic as s. It cannot independently certify entropy balance. The [thermal time proposal](https://arxiv.org/abs/gr-qc/9406019) motivates the question. The [variance of a modular generator](https://arxiv.org/abs/1807.07357) motivates the denominator. The commutative count register has trivial modular flow. A physical phase interpretation needs coherent comparisons on a larger algebra with the indicated spectrum and a measured conversion to duration.

For each projected thermal mode with mean N, β=log(1+1/N), h=log(1+N)+Nβ, clip the count at L, retaining the overflow with probability pₗ=exp(−Lβ). Summing that finite distribution gives

    Cᵢ = (1−pₗ)[β²N(1+N)+pₗh²] − 2Lβpₗh,
    sᵢ = [(1−pₗ)β − Lpₗh/(N(1+N))] δN,
    E[uᵢ²] = (1−pₗ)(δN)²/[N(1+N)].

Vacuum independence makes the first two quantities additive. Conditional on each displacement the number probabilities factor and their first change in t is linear in the squared displacement. The joint first-order score is therefore a sum of centred marginal scores, even after forgetting the label. This also makes their squared norms additive.

## Two readings with opposite signs

Supply a unit de Sitter vacuum with expanding time −log m. Fix the past diamond of a comoving observer from 2m to m. Its flat radius R=m/2 gives a vacuum duration log 2. Use the scalar comparison and one spatial derivative in the same band [1/4,1/2]. For squared displacement w the probabilities obey

    P₀=exp(−w/(1+N))/(1+N),     P₁/P₀=N/(1+N)+w/(1+N)².

Average probabilities over the launches before taking log(P₀/P₁)/β. The two derivatives per m⁴ are **+.0429940 and −.0425581**. At m=.2 and t=1/64 the finite differences divided by t are +.00007147 and −.00006809. The four probabilities used per comparison exceed .10. Absolute errors e≤10⁻⁸ in each cost at most 4e/[(.10−e)tβ]<.000013. This is a sufficient accuracy requirement. The test supplies no trial budget.

## 2b · What a resting observer could infer conditionally

Now **hypothesize** a fractional proper duration change b at fixed chart displacement, with unchanged light cones and spatial homogeneity. For ds²=A⁻²(−dm²+d**r**²), A=m+t f, one needs f=−mb. On these contrasts s=σR⁴, so f=αm⁵ with α=σ/(16C₀). Keeping the cosmological subtraction fixed gives the chart components

    δ(G+3g)₀₀ = 6f′/m² = 30αm²,
    δ(G+3g)ᵢᵢ = 2f″/m−6f′/m² = 10αm².

The [independent material slopes](current_ball.md) have density ρm² in this chart, with ρ=1 for the scalar and 1/2 for the electric plateau. As the bins refine, σ tends to 8π²ρ/15. The putative coefficient κ=30α/ρ then scales as π²/C₀. The constant scalar control has zero stress with a nonzero rim term and fails this interpretation.

| Resolution | Total modes | C₀ | Scalar κ | Electric κ | Ratio |
|---|---:|---:|---:|---:|---:|
| 2 | 120 | 35.84 | .25838 | .16953 | .6561 |
| 4 | 1,120 | 439.15 | .02244 | .02024 | .9020 |
| 8 | 38,400 | 17,238.99 | .00057251 | .00056896 | .9938 |

At resolution 8 removing the six unperturbed Maxwell channels raises the scalar value to .00143129. About 99.46% of the scalar squared score remains outside the common rate. Refining even one fixed frequency octave adds unboundedly many modes with positive limiting variance bounded below on that octave. Hence the common coefficient tends to **zero** under this refinement. A positive universal coupling would require a physically selected finite register or a different prescription. Even matching C₀ to the [horizon normalization](../row_28/screen_variance.md) would leave the frame test.

Reproduce from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.modular_dial`. The adjacent tests enumerate small words and compare both independent field calculations. The Lean file checks finite regression and conditional arithmetic.
