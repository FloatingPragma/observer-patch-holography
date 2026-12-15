# Can B, C and D read the action as a local source?

**Two consecutive stops suffice to infer the entire steady action spectrum from the three holders alone.** At any one of the four equal-count stops there are two preparations with identical statistics for every BCD measurement and different mean action. Even with all four stops, a sum of nonnegative local scores that gives quiet exactly zero cannot reproduce this action. The two-stop calculation works by subtraction.

[Decoder and examples](regional_action.json) · [Replay](regional_action.py) · [Exact ranks and spectral checks](test_regional_action.py) · [Common sign experiment](overlap_budget.md)

## 2a · One detector, two stops

Use [A…G](seven_flow.md) from `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are prepared follow-ups with equal charges, one colour 2 among six colours 1, a fixed exterior at G, aligned trials and each holder's continuing writes including waits. Keep all results. Prepare any mixture invariant from five to nine under the registered sweep F. The seven distinct phases give seven mode weights pₖ. Use the [action's continuous release branch](edge_action.md) with frequencies ωₖ in radians per four writes and quiet ω₀=0. Define E=Σpₖωₖ.

On fresh unprobed copies stop B,C,D at five or at six. At each holder read the ± sign of (Z+√3 X)/2 with Z positive on colour 1 and X exchanging 1 and 2. The fixed tilt and relative phase are apparatus calibrations. At five keep the individual sign means at B and C. At both stops keep the same-trial product means τ on BC and BD. Recover

    nᵢ = 1/2 − mean sign at i,
    hᵢⱼ = (4τᵢⱼ − 1 + 2nᵢ + 2nⱼ)/3 = 2 Re ρᵢⱼ.

Here n is the mark probability, ρ the matrix in the one-mark basis. The product has only diagonal and exchange terms on this sector. For all steady inputs n_B=n_D and the three probabilities agree across the four stops. Thus the two single means from five suffice.

Use the seven real coordinates I, ReHerm F, ImHerm F, …, ReHerm F³, ImHerm F³. These span the steady algebra because a degree-three trigonometric polynomial vanishing on seven distinct phases is zero. The [test](test_regional_action.py) verifies the population equalities on this basis. The measurement matrix with rows

    normalization, n_B, n_C, h_BC(5), h_BD(5), h_BC(6), h_BD(6)

has determinant 1/4096. The [coefficients](regional_action.json) predict every mode probability and E. Uniform absolute error ε on each of the six measured means contributes at most 32ε to E, with exact normalization, settings and steady preparation. The independent [six readings at eight](guide_balance.md) can test these weights. Six scalar means are minimal for linear recovery of all six independent weights.

**Control.** At five take equal-amplitude superpositions of marks at E and G with relative phases ±π/2. Both put the mark outside BCD at both stops. All local reports agree. Their action means differ by more than .65. They are not steady. This inversion needs the preparation condition.

## The Gibbs comparison

Supply pₖ★ proportional to exp(−βωₖ) with a fixed β>0. The derivative of the **whole guide's** entropy at this reference equals βδE in every normalized direction. This follows by differentiating −Σpₖ ln pₖ. Thus the three holders can infer that derivative. Neither choosing the Gibbs preparation nor inferring a whole-guide quantity identifies it with the bulk entropy of BCD.

For a direct test, use β=1 and add ±Y/1024 to the preparation at five, where Y is the unscaled [steady change](guide_balance.md) below. The minimum reference weight exceeds .012 and the Frobenius norm of Y is below 10, so both preparations are positive. The entire BCD register agrees at five. At six the positive arm minus the negative arm changes each of h_BC and h_BD by −1/256. Each raw product mean changes by −3/1024, resolvable if the absolute error per arm is below 3/2048 with exact settings. The corresponding E difference is about .004028. This compares probability slopes with the derivative at the reference. It does not use finite entropy differences as derivatives.

## Which regional operators fail?

For the following trace-zero directions the entries are the coefficients on the seven real basis elements above. Each direction admits sufficiently small changes of either sign about any faithful steady reference.

| Direction | Coefficients | δE |
|---|---|---:|
| Y | 504, −58, 812, −544, −40, 96, −208 | 2.062301 |
| U | −174, 25, −279, 188, 20, −40, 72 | 5.635266 |
| V | −1260, 416, −1969, 1460, 424, −504, 608 | 33.786980 |

**One stop.** The full register restricted to BCD consists of a three-by-three block plus the probability for no mark in the region. Off-block terms vanish upon forgetting the exterior. At five and eight Y changes neither. At six and seven U changes neither. The exact rank including trace is six in each case. This defeats every terminal BCD detector on that support, including a measurement of the regional negative log of the reduced Gibbs reference. Any number of independent copies at one such stop preserves the ambiguity.

At B7,C6,D6 use the [paired cut](overlap_budget.md) obtained by CD, BF, AB after five. On steady inputs it reflects the register at five, so it also misses Y. The combination of five with this particular partner cannot replace the consecutive stops above.

**All four stops, with nonnegative scores and zero quiet response.** A positive operator with zero expectation on quiet must annihilate its local support. At BCD this includes both absence and the uniform one-mark vector. The operator can see only the two-dimensional space of differences. With

    D = [[1,−1,0],[0,1,−1]],

the test gives D V_BCD Dᵀ=0 at all four stops, with rank six including trace for all these compressed readings together. The result includes the reflected partner. This excludes sums of positive BCD scores on these stops returning E, even with arbitrarily many settings on separate copies. A score allowed to have either sign relative to a reference escapes this requirement. The proof does not cover general sequences that disturb the release, joint coherent processing of several times or arbitrary asynchronous cuts.

**Resolution.** If the claimed linear score approximates E within e on every mode, then |δE|≤e Σₖ|δpₖ| on any invisible direction. The [interval calculation](test_regional_action.py) evaluates the basis polynomials at the six isolated action phases and quiet. It forces e>.120 on Y, e>.460 on U and e>.105 on V in the respective tests. For entropy derivatives in the global Gibbs convention multiply these bounds by β.

## 2b · Why a regional weight matters

A physical source need not put its entire E in BCD. There is also a local test of the [common-angle work proposal](edge_work.md). In direction Y/7 the six contact shares each increase by more than .015 on that proposed interpolation. Therefore every fixed nonnegative weighting with positive sum predicts a strictly positive response, at least .015 times that sum in phase units. **Every BCD-only entropy has zero derivative at five and its paired cut** on this same transfer, since the entire local probability law is unchanged. Independent of any Gibbs assumption, that excludes these shares as a common positive source for those regional records. This last test requires the transfer to belong to the proposed stress comparison, with the same support, reference subtraction and boundary convention.

A different distribution of work, signed stress or extra boundary records would need a separate comparison. The registered results establish an inference of a relative phase score from steady records. Absolute material energy, the physical region and its volume and area response remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.regional_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_regional_action"
~~~
