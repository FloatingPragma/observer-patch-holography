# Can 291 and 483 recover the central score in one visit?

**Yes, with two settings and three retained letters per trial.** Even two
repeat bits separate the [three prepared comparisons](outside_history.md).
There is a fourth stationary comparison on which both bits together miss a
change in the score. The two settings below cover arbitrary inputs.

## 2a · What to record

Use the [Level 4 follow-up](outside_history.md) on
288–291–290–481–483–480, indexed 0…5. This calculation uses the guide of
release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the aligned launch, equal charges,
fixed exterior and supplied basis controls. Use fresh copies and choose one
of the [four common bases](one_visit.md) uniformly. Just before A choose
291 or 483 with equal chances. This observer writes b. After one continuing
record, A on 12 and 34, this same observer writes u and the other writes v.
Neither 288 nor 480 takes part. Use separate preparations for the settings.

* U leaves the other observer's colour untouched before A.
* M measures that colour in the same basis before A and discards the answer.
  This is the corresponding marginal of the six-letter experiment.

Keep all trials. Give a hit with the following probability.

| Reply pattern | Hit probability |
|---|---:|
| u = v, including three equal letters | 0 |
| b = u ≠ v | 1/3 |
| b = v ≠ u | 1 |
| All different | 2/3 |

For hit probabilities p the [ordered central score](steady_source.md) at
the input is

    Q = 12(2p_M − p_U) − 3.

Either use the fractional weights directly or supply the extra randomness.
Absolute errors ε on the four rates of a two-preparation contrast cost at
most 72ε on ΔQ. In the fixed-repeat pair at t = ±1/32 the contrast exceeds
.000416, so ε = .000005 suffices. With exact settings and otherwise perfect
statistics a misclassification probability ≤ .0000018 per retained letter
also suffices by the union bound. These are separate accuracy requirements.
They assume controlled preparation and give no sampling confidence.

## Why the opposite pre-read matters

Write P for the odd projector and T for the registered turn
(I + i Swap)/(1 + i). The hit weights above give a score 12 hit − 3 whose
conditional mean is

    5 − 4[b=u] − 8[u=v] + 4[b=v].

Take 291 first, at site 1. Conditional on its pre-read b in the chosen
basis, the reply u has half the statistics of b and half those of the
incoming site 2 in this basis, also jointly with v. Indeed on the subspace
with site 1 fixed to b the two amplitudes for equal inputs add to one.
For distinct inputs the two outputs have orthogonal partner labels.
Consequently 2 Pr(u=v) − Pr(b=v) compares incoming 2 to the other reply.
After this cancellation b is summed out. A common-basis match averaged
over the four bases has effect (I−P)/2. Thus 3 − 4 Pr(b=u) reads P₁₂.
In U the opposite reply is the output at **4**. In M it equally samples
incoming 3 and 4. The two score effects for this orientation are

    U = P₁₂ + 2 T₃₄† P₂₄ T₃₄,
    M = P₁₂ + P₂₃ + P₂₄.

The sum P₂₃ + P₂₄ commutes with T₃₄. Hence 2M − U gives
P₁₂ + 2 T₃₄† P₂₃ T₃₄. Reflecting and averaging gives exactly Q. This
operator identity holds with arbitrary correlations to the other holders.
The [check](test_two_replies.py) contracts every detector effect on the
81-dimensional space of four trits and compares all matrix elements.

**Stationarity alone does not fix the sign.** In the stationary fixed-Q
control the U score has slope +.00135864 to eight decimal places while
the required slope vanishes. For these reflection-symmetric variations
the M slope is δm + δi − 2δPr(1=3), with the latter a common-basis match
on the input. Periodicity identifies the incoming central odd probability
with i. Computing 2δM − δQ gives the quoted U slope. Dropping a pre-read
from a stored history retains its disturbance. U requires separate trials.

## A finite entropy bound for any change from the calibrated preparation

Choose M with probability 2/3 and U with probability 1/3. Call an M hit
or a U miss a success. Report three flags, success, failure with 291
chosen or failure with 483 chosen. Write y for their probabilities. Then

    f = y₁ = (2p_M + 1 − p_U)/3 = (15 + Q)/36.

On separate copies at the same A input, use the [27 labels](exterior_balance.md)
for each of the ordered triples 123 and 432. Write x₂ and x₃ for those
two distributions and S for their mean entropy, conditional on the choice
of triple. This avoids counting the overlap as two independent records.
Let E be the entropy of y, all entropies in nats.

At the [ordered reference](ordered_reference.md), the two label lists
are Gibbs with β = 2 ln(2)/3. Each orientation has the same success rate
since the pair odds p and ordered correction d agree on the two triples.
In fact the M score is 3p and the U score is 3p − d for either choice.
Thus Q₀ = 3p + d and

    f₀ ≈ .4326529551,    y₀ = (f₀, (1−f₀)/2, (1−f₀)/2).

For any preparation on this guide at A, let Δ denote its change from this
reference. Averaging the negative reference log probabilities gives βΔQ
for the interior change and −ln(2f₀/(1−f₀)) Δf for the three flags.
Apply the [increment and divergence lemmas](ExteriorBalance.lean) to
each list and average the two interior identities. This gives

    K = 36β / ln(2f₀/(1−f₀)) ≈ 39.41024,
    ΔS + K ΔE = −meanⱼ D(xⱼ ∥ xⱼ₀) − K D(y ∥ y₀) ≤ 0.

The mean runs over the two triples. The inequality is strict whenever
any of these distributions changes. It allows zero bins and unequal
failure rates away from the reference. The [one-holder repeat](outside_history.md)
requires a correction when the total or pressure varies. The two settings
here allow both to vary and require no periodicity of the new preparation.
The [direct check](test_two_replies.py) compares
the three flags with independent interior measurements on all six
pre-A preparations from the end experiment, including asymmetric failures.

The choice of which flags to keep is supplied. With just the binary
success bit the exterior entropy derivative per unit Q is
ln((1−f₀)/f₀)/36 > 0, the same sign as β. No positive coefficient
can then cancel both first variations for a change with nonzero Q slope.
The three-flag bound measures a property of this recording protocol.
It gives no independent reason to identify E with a physical area.

## When two repeat bits suffice

In M keep both initial letters. Compare each with its own reply and write
R for the mean of the two repeat probabilities and X for the probability
that exactly one repeats. Conditional on the two incoming pair matches
in the common basis, X is zero if both match and 1/2 otherwise, by
independent half turns. In the fixed-repeat control the individual rates
agree between preparations, while X has slope +.001132237. The two signs
at ±1/32 differ by more than .00007076. An absolute error ≤ .000035 per X
resolves the contrast, or a misclassification rate ≤ .000008 per letter
with all other errors absent.

For changes in the span of the three published directions,

    ΔQ = α ΔR + γ ΔX,       α ≈ 3.82438,   γ ≈ 5.88046.

The directions have rank two. The [test](test_two_replies.py) solves on
the first two and verifies the third with exact rational arithmetic.
One can even count a single flag, accepting one repeat certainly, two
with probability α/(α/2+γ), and neither with probability zero. Multiply
its probability change by α/2+γ.

For a countercontrol take the [same 15 preparation columns](outside_history.md)
and set both undisturbed outside variations to zero. The resulting space
has dimension three. Impose δR = δX = 0 and normalize the remaining
direction to unit sum of absolute coefficients. Both signs at 1/32 are
admissible by the same uniform-component bound. Reflection equalizes
the two repeat marginals, so the **entire joint bit distribution** agrees,
yet |δQ| exceeds .0049646. The test computes the incoming diagonals with
integer sweep powers, using common rotation symmetry of these directions.

## 2b · Scope

The one-stop exclusion for the four undisturbed outside holders persists.
The extra information uses a matched pair of records across A, even when
estimating Q at its input. This tests the calibrated source comparison.
A physical area response, fixed proper volume and a common stress
normalization still need independent justification.

Run from RER.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_two_replies"
~~~
