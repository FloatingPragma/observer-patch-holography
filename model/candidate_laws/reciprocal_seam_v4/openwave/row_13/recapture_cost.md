# Does the next contact price identify a recaptured ten?

**The first meeting between the teams lowers the next mean price by exactly π/6 against a reset. A release with no split measurement can reproduce that mean.** A different colour test distinguishes the specified recapture from either matched launch class. Allow coherent combinations of both classes and even that distinction can vanish.

[Split and return protocol](retention_sign.md#a-split-that-can-imitate-the-sign) · [Recorded settings](retention_sign.json) · [Exact tensors and numerical checks](test_recapture_cost.py)

Use the same twelve holders, four counts per sweep including waits, exterior and signed launches. These are simulated follow-ups on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At count 36 record the indicated split and both alternating colour triples D. At 40 select the indicated layout, leaving the names unread. The comparison launch goes directly to the same layout test at 40 without an earlier measurement.

| Matched class | Split at 36 | Select at 40 | Sum Q of squared cuts |
|---|---|---|---:|
| N | 051110151144 | 050111151144 | 29 |
| P | 051110141145 | 050111141145 | 47 |

## The first count after selection

Each bond alone can change the multiset to its left and acts only once. Reaching either selected layout forces transfers at 4, 3, 2 in that order. The only colour turns are on ranks 5,6 and then 3,4. The first adds a phase on D. The selected colour is therefore u = T₃₄ D with T = (I+iS)/(1+i) and S the corresponding swap.

On fresh copies choose bond 4 or 8 uniformly and test its exchange sign. Write A for the layout frequency and C for layout with the chosen sign odd. Bond 0 sees a vacancy and a lower, so its exchange with the required link update has zero mean on this sharp layout. The [next visit generator](work.md#keep-the-same-observer-preparation-and-clock) thus has conditional mean

    Q/108 + (π/4)(1 + 4 C/A).

On u the mean signs of ranks 2,3 and 5,6 are −1/3 and −1. Indeed S₂₃ has mean −1 on D and S₃₄ S₂₃ S₃₄ has mean 1/3 across independent triples. The interference term vanishes because both tensors are real. Hence C/A = 5/6 and the price is Q/108 + 13π/12. Resetting the colours to D gives C/A = 1 and Q/108 + 5π/4. These exact values concern one count, in radians. Selection can itself change the price.

## What the unmeasured flight can imitate

Use the three minority amplitudes in A,B,C order within the matched class. For the first basis input the joint difference 6C−5A is below −10⁻⁷. For normalized (1,−i,0) in N or (1,0,1−i) in P it exceeds +10⁻⁷. Mixing those trials therefore reproduces the recapture mean.

Instead ask for the layout **and rejection of u**, with joint rate B. A supplied inverse turn on ranks 3,4 followed by the determinant tests implements this comparison. The recapture always passes on that layout. For any matched mixture or coherent launch, B exceeds .10 A in N and .28 A in P. This diagnoses the particular recapture alternative on the selected trials. It cannot certify an uninterrupted identity.

Now permit all six launch amplitudes. Let X take them to the unnormalized five [colour amplitudes](octet.md#where-the-three-bits-come-from) after the layout test. On a uniform mixture of the six inputs resolve the output colour in a supplied coherent analyser. For each layout the joint readings give XX†/6 > 9 × 10⁻⁹ I at nominal precision. Thus X is onto. For each layout separately a coherent input proportional to X†(XX†)⁻¹u reproduces u after selection. **Every subsequent test of the selected guide alone then agrees.** The success rates and the earlier records need not agree. Furthermore, at a later fully resolved layout the three odd signs together have rank one on this colour space. Keeping only those successes also erases the earlier colour information.

## Precision

The test reconstructs each form from basis probabilities and pair superpositions with relative phase 1 or i, using the [binary reconstruction](escape.md#how-36-binary-frequencies-suffice) on inputs or outputs as indicated. Integer minors on the rates rounded to trillionths give B−.10 A or B−.28 A above 6 × 10⁻⁹ I and the output bound above. Total absolute error ε per rate costs less than 7ε per three-input form or 13ε for five output dimensions by row sums. At ε = 10⁻¹⁰ the losses on the three comparisons are below 77ε, 9ε and 13ε respectively. This is an assumed resolution including propagation and rounding. No finite sampling precision or conserved binding price follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_recapture_cost" "$p.test_retention_sign"
~~~
