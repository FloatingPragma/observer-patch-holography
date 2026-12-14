# Two local cost readings recover the full modular comparison

**Five choices of where and when to make the second reading suffice.** On the [nested preparations](nested_stress.md), the first reading changes the subsequent probabilities. Keeping this effect gives information missing from every undisturbed active cost distribution.

[Calculation](cost_history.py) · [Decoder and rates](cost_history.json) · [Checks](test_cost_history.py)

## 2a · How to measure

Use the same Level 4 path 291–290–481–483–480, [bridges and exterior](shared_relays.md), seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number links from 1. Use fresh copies of each stationary, rotation-invariant preparation supported on common two-colour planes. Before A, 481 and 483 on link 3 jointly measure exchange parity. Keep the whole even or odd subspace coherent. Each odd result carries π/2 radians of exchange cost, each even result zero, with identical electric terms. Continue the release with no reset. At the specified count, before the next visit, the two parties on one active link measure its parity.

| Setting j | Elapsed records | Second link |
|---|---:|---|
| 1 | 1 | 290–481 |
| 2 | 1 | 483–480 |
| 3 | 2 | 291–290 |
| 4 | 2 | 481–483 |
| 5 | 3 | 290–481 |

Let p be the first odd rate. Let oⱼ and eⱼ be the **joint** probabilities of a second odd result with first odd or first even respectively. Keep every trial in the denominator. The measured vector is

    (1, p, e₁, e₂, o₃, e₃, o₄, e₄, o₅, e₅).

Apply the first coefficient column in the receipt to the change of this vector to recover the [full reference modular response](history_entropy.md). Divide each stored coefficient and rate by 10¹⁰. For the two [matched cost preparations](nested_stress.md#a-change-invisible-to-the-instantaneous-action) switching from minus to plus changes only o₅ in this vector, by −.000075. The predicted whole response is +.00052218 nats. The independent delayed-colour reader agrees. With absolute error ≤10⁻⁶ on each unrounded rate in each trial the coefficient norm below 52 costs less than .000104 nats per contrast, assuming the calibration. The response is a directional entropy derivative. Finite entropy would require the additional nonlinear conversion.

## A held prediction using just the first four choices

In a separate copy replace both cost measurements with the [signed π/6 experiment](../row_27/port_pulse.md). Let S be 481's aligned count-three match rate after the positive exposure at 291 less that after the negative exposure. The two arms have input difference i[P,ρ]. In the stated family the exact prediction is

    24 S = −2 − 3e₁ + 6e₂ − 10o₃ + 16o₄.

On the separate [history controls](../row_27/hidden_signal.md), replacing minus with plus changes S by −.00018525. Direct propagation of the complex port checks this prediction. The matched cost preparations above instead give zero change in S. The prediction uses no observed phase-pulse rates for calibration.

## Scope and minimality

For each first result propagate its unnormalized projection, then trace against the second odd projector. Even terminal rates follow by subtraction. Use the [ten-dimensional stationary family](single_history.md#finite-verification). As probes take the plane identity and Hermitian real and imaginary combinations of powers 1 through 5 of four times the sweep. The permutation readings are unchanged by the common rotation average. In the binary plane the joint probabilities on these unnormalized probes become integers after multiplying by 512. Each projection and each layer costs at most a factor four in the denominator, and the terminal trace costs two. Intermediate magnitudes are bounded by 32 times the probe norm (at most 2048) before clearing denominators. Exact ranks including normalization are **4, 7, 8, 10** through counts 0, 1, 2, 3, allowing either first active link and either terminal active link. The selected ten columns already have rank ten. With first link 3 fixed and counts through three, all four-setting subsets have rank at most nine. This establishes minimality for full reconstruction in this class only. The signed identity is checked on the same probes after rotation averaging, clearing the plane moment denominator 2520.

**2b · What remains open.** Exchange costs are material readings, but the decoder uses the supplied reference modular operator and the known gates. A fit to that operator does not derive a new gravitational action. The recorded parity measurement is an extra intervention. The [common stress test](nested_stress.md) still needs an independently derived conserved response, a physical normalization and bounds on the region correspondence.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.cost_history"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_cost_history"
~~~
