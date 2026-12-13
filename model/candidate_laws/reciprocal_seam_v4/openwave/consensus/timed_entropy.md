# Does retaining the observer's clock change the entropy test?

**Four possible stopping ages make the first entropy variations agree on both pairs. Five suffice through second order for colour-invariant trials.** Retaining the age still makes a measurable difference at finite amplitude. No fixed distribution of integer sweep ages removes it for every trial.

[Pulse predictions](timed_entropy.json) · [Calculation](timed_entropy.py) · [Exact checks](test_timed_entropy.py) · [Contact action](lapse.md) · [Geometry premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253)

## Keep the age with the report

Use the [admitted preparation](area_action.md#which-comparison-is-stationary) of three colours on 0–16–12 and a balancing lower at 3. Reference R is uniform on the 26 directions orthogonal to the alternating ray. From release give A = 16–12 the first visit, B = 0–16 the second, then repeat. Every holder counts its continuing records, including waits. The age k labels the record after 2k undisturbed counts **before** a terminal measurement.

Use [tag and control copies](volume_response.md) for each pair and age. For A, replace the colour at 0, then read the match at 12 after three visits. For B replace at 12 and read at 0 after two. Five possible ages require through count 11. Four times the tag-minus-control frequency less 1/3 gives the odd probability of the untouched pair at that age. Independent copies prevent one pulse from disturbing another test.

The target is the entropy of the nine pair outcomes **conditional on the recorded age**, hence the weighted mean of the entropies at each age. The fixed entropy of the independent stop draw can also be included in the joint register. For a colour-invariant preparation the six even channels each have weight (1−p)/6 and the three odd channels p/3. In nats,

    H(p) = −(1−p) ln((1−p)/6) − p ln(p/3).
    p₀ at the reference = 4/13,    H′(4/13) = ln(9/8).

These are inferred pair entropies under the stated symmetry. They differ from the entropies of the binary pulse records. At the reference even an asymmetric perturbation has the same first derivative per unit odd probability, since all channel weights within each sign are equal there. Higher orders below assume colour invariance.

## Match the first and second variations

By the [exact three-repeat identity](duration_source.md#why-three-readings-suffice), if pₙ denotes the sign of the next active contact then

    q = (2pₙ₋₁ + 3pₙ + 2pₙ₊₁)/7,
    pₙ = q + a cos(nω) + b sin(nω),    cos ω = −3/4.

At age k the two fixed pairs A and B read p₂ₖ and p₂ₖ₋₁. B preserves its own sign while active. At k = 0 the index −1 simply labels its launch sign. The conserved duration response is P = 5/108 + 2gq in expectation.

Choose the stopping distribution before preparing any trial. Write W(t) = Σ wₖ tᵏ. To cancel both quadratures of the linear variation, W must vanish at z = exp(2iω). Its cosine is 1/8 so a real W is divisible by 4 − t + 4t². The negative middle coefficient excludes this degree alone. Multiplying by 1 + t gives the first schedule below. To cancel the second harmonic too requires the factor 16 + 31t + 16t² since cos(4ω) = −31/32. Their product has positive coefficients.

| Matched variation | Weights from k = 0 | Last k |
|---|---|---:|
| First | (4, 3, 3, 4)/14 | 3 |
| First and second | (64, 108, 97, 108, 64)/441 | 4 |

These are minimum spans for common nonnegative integer ages and **all** oscillation phases. Both pairs give δH = ln(9/8) δq = .07498300935 δP. For an affine perturbation of amplitude t with first-order coefficients δq, a, b, the second schedule gives the same coefficient of t² on both pairs,

    −[(δq)² + (a²+b²)/2] / [2(4/13)(9/13)].

The independently checked [weighted exterior completions](area_action.md#a-separate-test-with-an-outside-holder) are 3 and 8/3. The derivative of their mean log weight is −ln(9/8) δq. The sum with the first entropy variation is stationary even with the age recorded. The identification of that log weight with a physical area term, the common proper volume and stress normalization remain open. The [radar constraint](reciprocal_radar.md) still applies.

## What the clock reveals

Let X be A's odd projector and Q the operator for q. Add t(X−Q)/√(3/14) to R. This traceless direction is supported in the two mixed branches and has nonzero eigenvalues ±1. At t = ±1/52 both trials are positive. The resulting pₙ is 4/13 + 16√(3/14)t cos(nω). The checks also generate the independent sine direction using B. A stationary control transferring weight from the symmetric to the low mixed branch gives entropy slope .0366326163 with zero dependence on age.

At +1/52 both schedules give the pooled entropy H(4/13) = 2.19572518 on both pairs. Subtracting the entropy conditioned on the clock gives the information lost by dropping the age.

| Schedule | Loss at A | Loss at B | Conditional entropy A minus B |
|---|---:|---:|---:|
| Four ages | .02549242 | .02776263 | +.00227020 |
| Five ages | .02426562 | .02402667 | −.00023895 |

For the five ages the cosine third moments differ by −22099/2097152. Since H‴(4/13) is positive, disagreement already appears at cubic order. At probability error 10⁻⁵ per raw arm the odd error is bounded by .00008. On [.16,.46], containing the tested oscillating probabilities with that allowance, |H′| < 1.1. The resulting paired error at most .000176 resolves even the smaller difference. This is a target resolution with ideal pulse calibration.

## Why a universal stopping law fails

For any finite order one may multiply positive delay polynomials cancelling each required harmonic, as in the [finite stopping rule](lapse.md#a-finite-stopping-rule-and-an-all-time-bound). Suppose even separate fixed distributions W_A and W_B over nonnegative integer sweep ages made the tagged entropies identical for all small oscillations of all phases. In the nth amplitude derivative the highest phase harmonic has nonzero coefficient proportional to H⁽ⁿ⁾(4/13). The first derivative is given above and every higher one is nonzero by differentiating the two logarithms at unequal weights. Bounded derivatives near the reference permit the weighted sums. Equality would require

    W_A(exp(2inω)) = exp(−inω) W_B(exp(2inω))    for every n ≥ 1.

The number exp(iω) cannot be a root of unity because 2 cos ω = −3/2 is a rational noninteger and hence cannot be an algebraic integer. Its positive powers are dense on the circle. Along a subsequence tending to −1, both W arguments tend to 1. Each probability series is continuous there by absolute summability. This would require 1 = −1. The obstruction covers countably supported fixed choices too. It concerns this tagged pair entropy and these stops. It leaves adaptive protocols, other regional terms and the first-variation theorem untouched.

## Replay

Level 1 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart supplies wiring for simulated follow-ups. Omit `--mounted` to use only the deposit.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.timed_entropy" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_timed_entropy"
~~~
