# Weighing a standing wave by refraction

**Three charge frequencies at one end give an inertial coefficient of 2 in cells and sweeps. Three at the other end give a relative price of .37037037 radians per sweep.** Both follow from the same stationary launch without an input value of the exchange angle, work, gain or rest energy. At twice the winding, a second launch predicts a held-out charge ratio of .31564683. A separate comparison on one live cut checks the conversion from local counts and detects a whole turn lost at high winding.

[Terminal records](refraction.json) · [Calculation](refraction.py) · [Independent tests](test_refraction.py) · [Guide preparation](step.md) · [Seven-holder impulse](force.md)

## What the holders compare

Use the 200-holder Level 4 guide of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the contacts and priorities. These are simulated follow-ups. Enrol the path, its held exterior and the return for the cut between 4927 and 4925 as in [the guide receipt](step.json). One lower travels among identical colours. In every location alternative each path cut reads −2 on the lower's right and +2 on its left. Add integer winding u on the central cut and close it outside. The electric price consequently has two plateaus, with a step f per count proportional to u. Each holder counts five records from release, including waits, for one sweep.

Supply a coherent pure stationary line of this loaded guide, with all its electric writes. On fresh copies read the lower's location after one sweep. In order from each outer end inward the first three frequencies for u = 1 are

| Holders | P₀ | P₁ | P₂ |
|---|---:|---:|---:|
| 4174, 4175, 4173 | .00811434 | .00165405 | .00404518 |
| 175, 174, 162 | .00812772 | .00445112 | .00093302 |

The simulation supplies lines by diagonalizing one sweep and propagates each input through the native visits. The index counts from zero in increasing sweep phase starting at −.01 radians after dropping a common price. Index 45 gives the table. The decoder sees only these six probabilities. Any resolved pure line on the stated branch works. Selecting or verifying such a line experimentally is an additional premise. A stationary histogram alone does not certify it.

## Why three readings determine the curvature

On either plateau divide out its own common price. Write the residual sweep multiplier as λ = exp(−iθ). At a balanced visit the stay and transfer amplitudes are r = exp(−ig)c and t = i exp(−ig)s for c = cos g, s = sin g and an unknown 0 < g < π/2. Let

    z = exp(−iθ/2),    x = sin(g − θ/2) / s.

Start just before the endpoint's visit. Every individual visit preserves the location probabilities of this line. Indeed the total probability to one side of an edge returns each sweep, and only that edge's single visit can change it. This also permits starting at the right endpoint in its own local order. Write A and B for the first pair's incoming amplitudes, and C for the third holder's just before its next visit to the second. Remove the plateau phase count by count. Their squared magnitudes are P₀, P₁, P₂. The two contacts give

    λ A = r A + t B,    λ B = r (t A + r B) + t C.
    B/A = 2xz − 1,      C/A = 2xz B/A − λ.

The second identity uses t² − r² = t − r. It holds whichever contact came first in the recorded sweep. Squaring gives P₁ − P₂ = (4x² − 2)(P₀ − P₁). Choose θ in [2g − π, 2g + π). For a propagating line with 0 < x² < 1, θ lies in (0, 4g) and

    (P₀ − P₁)/P₀ = 4x c (√(1 − s²x²) − c x).

The bracket is positive. Use the branch with P₀ > P₁ at each end. This excludes zero contrast and resolves x as the positive cosine of the wave number per link. Inverting,

    x² = [2 + (P₁ − P₂)/(P₀ − P₁)] / 4,
    h = (P₀ − P₁)/(4x P₀),
    c² = h²/(1 − x² − 2xh).

The [balanced propagation law](force.md#predict-an-independent-phase-reading) is θ = 2g − 2 asin(s cos k) for a wave number k per link. Thus θ = K²/(2M) + O(K⁴) for K = 2k per cell and **M = 2 cot g**. This is the curvature of the same free dispersion on a balanced plateau. Its long-wave continuation uses the gate family. The finite box itself supplies discrete lines. Here M = 2, or 5M/4 = 2.5 in links and local counts. The five-count conversion matters when comparing other guides.

## A held prediction and an independent clock check

Let x and y be the left and right inferences. Both arms carry one stationary multiplier, so the relative phase per sweep is

    Δ = θ_left − θ_right = 2[asin(s y) − asin(s x)] = 5 f modulo 2π.

The table gives x = .63833234 and y = .85978029. For u = 2, use line 65 and only its left triple to obtain x′ = .25680812. The integer winding doubles the measured step. On the same positive branch calculate b = asin(s x′) + Δ and y′ = sin(b)/s. Predict P₁/P₀ on the right from 1 − 4y′ c (cos b − c y′). At 174 relative to 175 the predicted and directly read ratios agree within 10⁻¹¹. A zero step would preserve the left ratio .41761. This is a conditional prediction on a selected line. Its absolute weight on the right and the transmission of a travelling packet are separate questions.

Independently start sharply at 4927. It waits once and visits 4925 at count two. On separate stops compare transfer p = |B|² and the two coherent rates e = |A+B|²/2, q = |A−iB|²/2 for the outgoing left and right amplitudes. These last two tests require the indicated phase standard and the electric interchange without a retained path mark. With ω² = g² + (f/2)² the two amplitudes up to common phase are cos ω + i(f/2) sin ω/ω and i g sin ω/ω. Hence

    d = (e − 1/2)/p = f/(2g),    H = √(1+d²),
    g = atan2(H, (q − 1/2)/p) / H,    f = 2g d.

This separate reading assumes p > 0 and 0 < ω < π. It gives g = .78539816 and f = .07407407 at u = 1. Zero and reversed winding give zero and reversed refraction. At u = 17 the local comparison gives 5f = 6.29629630 while the stationary waves give .01311099. They differ by exactly one turn within numerical accuracy. A changed exchange angle π/6 in the control gives M = 3.464102 with the original one-winding step.

## Precision and scope

With total absolute error 10⁻⁶ per input frequency, interval propagation gives 1.99490 < M < 2.00513, .36671 < Δ < .37403 and .29252 < P₁/P₀ < .33850 for the held prediction. The independent visit gives .07407 < f < .07408. The intervals propagate assumed errors around the unrounded receipt. They do not certify the preparation, a shot count or the numerical eigensolver.

One way to bound line impurity for a pure input is a coherent return test after one sweep U. Given a certified minimum chord spacing σ of its simple multipliers and failure probability η = 1 − |⟨U⟩|², the largest line weight is at least 1 − 2η/σ². Expanding η gives the sum over unordered pairs of weights multiplied by their squared chord distance. The pair products sum to (1 − Σ pᵢ²)/2 ≥ (1 − max pᵢ)/2. Thus each sharp probability can differ by at most √(2η)/σ from its nearest pure line. Budget that error separately. The recorded spacings are numerical diagnostics only.

These comparisons infer an inertial response on a prepared charged guide. An additive price common to all lower positions cancels throughout. Absolute rest energy, a freely formed excitation, and the identification of either nine-holder composite remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.refraction"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_refraction"
~~~
