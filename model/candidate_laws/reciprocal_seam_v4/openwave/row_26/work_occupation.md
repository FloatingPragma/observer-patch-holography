# What does the factor Q/d measure?

**Twice the distance in amplitude after one sweep, for a single phase mode.** The corresponding positive operator is conserved on every colour preparation. Two launches with one marker each can have different means even when their one-sweep contrast agrees. The factor does not count the number of markers.

[Interior translation test](work_translation.md) · [Six standing modes](phase_source.md) · [Checks](test_work_occupation.py)

## 2a · Returns relative to the same blank

Use the Level 4 follow-up on 288–291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the equal-charge colours and exterior fixed. One sweep F takes two continuing records including waits. Measure phases relative to the all-1 word, cancelling the common electric phase.

On a repeating interior mode write the return as exp(−iθ), with 0≤θ≤π. The [translation equations](work_translation.md) give d² = 1+sin θ and q = 2(1+sin θ−cos θ). The [one-marker phase proof](phase_source.md) gives the same sweep polynomial Q on the finite reflecting guide. On this phase interval,

    d = sin(θ/2)+cos(θ/2),
    q/d = 4 sin(θ/2) = 2 |1−exp(−iθ)|.

The observed central quadratures in the B-first interior test give the change Δu at 290 and 481 after two counts. The launch has squared weight 1/3 there and both components return with the same factor. Hence 2√3 ‖Δu‖ gives q/d at all six tested branch and pitch settings, without using the odd readings. This first return does not make the finite launch a sweep eigenmode.

For the actual finite sweep define N = 2|I−F|, using the positive square root of (I−F)†(I−F). On the marker N = Q (I−Im F)⁻¹ᐟ². For **any** of the 729 colour inputs the definition by F commutes with F. Interchanging sweep origins conjugates F and N by the first turn, so the mean survives each visit using the corresponding origin. This gives one bounded extension. The marker data need not select it uniquely.

## What a finite detector can read

On a fresh trial interfere an idle arm and k complete sweeps of the same input, matching the blank phases. Supply coherent routing, storage and erasure of the branch information. The minus port gives

    pₖ = (1−Re ⟨Fᵏ⟩)/2,       ⟨N²⟩ = 16 p₁.

On the prepared standing modes the [single-receiver phase comparison](phase_source.md) also gives these rates from the real part of the relative fringe. For a general mixture use the supplied interferometer. The Fourier series of 4|sin(θ/2)| gives the positive sum

    Lₘ = (32/π) Σₖ₌₁…ₘ pₖ/(4k²−1),
    Lₘ ≤ ⟨N⟩ ≤ Lₘ + 16/[π(2m+1)].

Indeed integration against cos(kθ) gives coefficient −16/[π(4k²−1)] for k≥1. The constant is 8/π. The remaining coefficients sum in magnitude by telescoping. Absolute error ε per dark probability moves Lₘ by less than 16ε/π.

| Preparation | p₁ | p₂ | Mean N |
|---|---:|---:|---:|
| Alternating marker | 1/2 | 1 | 2√2 |
| Equal lottery of A low and A high marker modes | 1/2 | 1/16 | √5 |
| Equal lottery of the blank and [three-marker launch](one_visit.md) | 1/2 | 0 | 2 |

The first two use exactly one marker. The last uses sweep eigenvalues +1 and −1. Taking 4√p₁ would give the same answer in every row. Even without the modal promise the first and last intervals centred on the predicted rates at m=4 stay disjoint after allowing ε=.01, since their p₃ agree at 1/2 and p₄ at zero.

## Two limits on the interpretation

**Local scores.** Use the six-site A-first origin, number sites from zero. The [phase projectors](phase_source.md) at 4 sin θ = 0,1,3,4 give the end-to-end matrix element

    N₀₅ = −2/(3√5) + 2/√7 − 2/(3√2).

Thus markers shared by 288 and 480 with equal signs or opposite signs differ in mean N by more than .02722. Every single-time reading supported on a set missing either end agrees between those launches, since tracing out either end kills the relative phase. No sum of such readings can equal N. A delayed comparison can access the phase.

**Other colour sectors.** Write [ijk] for the unnormalized alternating tensor on the three specified sites. Supply

    x = ([014][235] − [023][145])/√48.

The A turn gives −ix and B gives −x. Hence F gives +ix. The [local score](pair_extension.md) is 9 by the three-stop detector. Extending the denominator as √(I−Im F) now gives zero on x. Extending the numerator by the measured local score would give division by zero. The bounded return comparison gives 2√2 instead. Also, for two independent guides each in the three-marker mode, the joint return is +1 while each returns −1. Applying the same contrast to the joint return gives zero instead of the additive value 8.

This comparison establishes a conserved phase-dependent weight. A particle occupation with local additivity, an independent rest energy and a metric source need further premises.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_occupation"
~~~
