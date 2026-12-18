# Does the initial number matter after a comparison?

**1 · Substrate and 2a · Observer measurements.** Two neighbouring observers share one position difference on two unit-weight corners. They keep the initial total number J, a signed pointer bin and a cutoff flag. They can ask further questions of both output meters. A numerical control on this one operation finds that forgetting J changes which preparation has the lower relative entropy, even when the output meters remain accessible.

## One finite gate

Run `.venv/bin/python -m model.candidate_laws.chime_v2.certificate`. The [calculation](certificate.py) uses the [finite instrument](CUTOFF.md) with d = 4, zero load shift and one half-edge comparison at level zero. The [source and reference](SOURCE.md) have number weights proportional to 2⁻ʲ and 2⁻⁽ʲ/²⁾ per site. J is read before the comparison. Both sources are diagonal in the number basis. The readiness and rank checks are fixed to success on this test.

For F = x₁ − x₂ and strength t = 1/6 the comparison amplitude is

    (t/π)^(1/4) exp(−t(F−y)²/2 − itF²/2).

The bins have boundaries −2, −1, 0, 1, 2 and include both tails. On the two sides of a density matrix let F have values f and g. Integrating the operation over bin b multiplies the spatial kernel by

    exp(−t(f−g)²/4 − it(f²−g²)/2) Pr{Y in b},
    Y Gaussian with mean (f+g)/2 and variance 1/(2t).

The code integrates the common coordinate against eight Hermite nodes, exact for the degree-twelve polynomial remaining there. On the two difference coordinates it compares 28 and 40 nodes. The largest branch entry changes by less than 10⁻¹². This is a convergence check. It supplies no rigorous rounding bound. The projected output retains levels zero through three on each corner. Each rejected branch resets to the product ground ray with its full missing trace and a visible flag. The overflow probabilities are 0.03449 for the chosen source and 0.06543 for the reference. All branches enter the scores.

## What J preserves

On the J sector the source is the reference times c·2⁻⁽ᴶ/²⁾, where c is the ratio of the two joint partition sums, reference over source. The same comparison acts on each, so every output block with that header has exactly that ratio by linearity. The numerical check compares all 7 × 2 × 6 matrices and finds maximum entry error below 10⁻¹².

Write σ and τ for these two outputs and R for any competing output on their common support with mean J at most 22/15. Subtracting their quantum relative entropies gives

    D(R ‖ τ) − D(σ ‖ τ) = D(R ‖ σ) + (log 2)/2 · (22/15 − E_R J).

This proves output optimality and uniqueness on the stated joint algebra. It does not require a unique input behind each possible output.

## Erasing the header

The competitors add or subtract ε times the diagonal perturbation

    (1, −2, 1, 0) ⊗ (1, 0, 0, 0) + (1, 0, 0, 0) ⊗ (1, −2, 1, 0).

It preserves normalization and each mean number. A first step of 0.003 raised both scores in both directions. A smaller step ε = 0.0002 resolves the local reversal. This is a constructed control. The scores below are in nats. The second column of scores sums over J in both operands before taking relative entropy.

| Preparation | Keep J | Erase J |
| --- | ---: | ---: |
| Thermal | 0.115004958 | 0.106284282 |
| Add perturbation | 0.115006918 | 0.106282649 |
| Subtract perturbation | 0.115006918 | 0.106288895 |

The reversal concerns this retained bin, flag and pair of output meters. An observer restricted to a different set of readings needs a separate comparison.
