# Can the single-marker conversion weigh a pair?

**The two conserved readings remain compatible at every filling. The conversion using a single delayed copy fails whenever at least two uppers and two vacancies are present.** Six holders give an even stronger test. Two preparations have identical returns at every whole-sweep delay, yet the larger sign sum goes with the smaller duration response.

[Exact checks](test_paired_duration.py) · [One marker](pair_reference.md#what-one-single-fixes) · [Open sign](../calibration/INVARIANT.md) · [Duration calibration](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative)

## What the holders compare

Take the six holders from 1557806961 through 1557806932 at indices 74…79 of the [Level 202 path](../local_energy/binding.json), or its first four. The source is 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The five priorities 47, 50, 48, 49, 42 put even bonds first at every overlap. These are simulated follow-ups. Supply an isolated guide, fixed exterior, zero electric field and k identical neutral uppers among n holders. Each sweep takes two matched continuing counts including waits. No reading interrupts the release.

Write Xⱼ = I−Sⱼ for the full-swap comparison and Tⱼ(g) = exp(−igXⱼ), with g = π/4. Let A apply all even turns, B all odd turns, U = BA, and H_A, H_B sum the respective Xⱼ. The measured odd probability is ⟨Xⱼ⟩/2. On separate terminal copies sum the incident odd probabilities just before each layer, then multiply by g to read the duration derivative per count in radians,

    D = g(H_A + A† H_B A)/2 = ig U† ∂g U / 2.

Its conserved mean P keeps each full equal-phase block of D. On stationary preparations D gives the mean of P. Read Q = Q_A separately with the end-corrected sign menu. These tests require coherent exchange analysers. Count all detector operations separately.

Interfere an idle arm with a one-sweep arm multiplied by i, erase the arm record and take the plus port F = (I+iU)/2. Use the uniform coherent superposition over the same stock to set the zero phase. Score failed ports as zero. For one upper the [single-marker formulas](pair_reference.md#what-one-single-fixes), divided by two for duration per count, give

    F† P F = (g/4) Q.

Choose the sharp placement uniformly at random. This mixture stays stationary after filtering since FF† commutes with U. The success-weighted first D and the unfiltered Q therefore test the proposed identity directly. On four holders with two uppers the scaled readings (4/g)⟨F† P F⟩ and ⟨Q⟩ are **8/3 and 10/3**. Absolute errors ≤.3 each on these scaled means still separate them.

## Why every nontrivial pair fails

For 1 ≤ k < n put C = binom(n−2,k−1). Each Xⱼ has trace 2C. Summing incidences gives tr Q = (3n−2)C and tr D/g = (n−1)C. To return a sharp word w in a single sweep no unlike pair can transfer across any cut. Each bond acts only once. Hence, writing b(w) for the number of unequal neighbours,

    tr U(g) = Σ_w a(g)^b(w),    a(g) = (1 + exp(−2ig))/2.

At π/4, a = (1−i)/2 and a′ = −1. Using tr(DU)/g = (i/2)∂g tr U and replacing P by D against FF† gives

    tr[(4/g) F† P F − Q] = −n C + Σ_w b(w) Re[a^(b(w)−1)].

Exactly two words have b = 1. For b ≥ 2 the real part is at most 1/2. Since Σ b = 2(n−1)C, the defect is at most 1−C, strictly negative for 2 ≤ k ≤ n−2. For two uppers and n ≥ 3 the counts at b = 1,2,3,4 are 2, n−2, 2(n−3), (n−3)(n−4)/2. The defect is **−(n−3)(3n−4)/2**. At n = 3 the pair is a single vacancy. At n = 2 both occupied gives zero signs.

## Delays alone cannot repair the conversion

The [exact six-holder vectors](test_paired_duration.py) x and y use the lexicographic order of occupied pairs. Their squared norms are 14 and 6. Both normalized preparations have sweep multiplier −i. Here are the two sums of odd probabilities and the conserved responses.

| Input | Before A | Before B | P/g | Q |
|---|---:|---:|---:|---:|
| x | 4/7 | 5/7 | 9/7 | 3 |
| y | 1 | 0 | 1 | 4 |

These coherent preparations are supplied. Each duration sum and each Q is accessible on fresh copies at any complete sweep. The measured ratio Q/(P/g) differs within a single phase. Thus no scalar filter f(U), even with arbitrary delays, satisfies f† P f = c Q for any common nonzero c on this guide. The comparison rules out that prescription for pairs in general. It leaves detectors that resolve other information within a phase.

## What does transfer

**Q and P commute**, including within degenerate phases. For the proof only, vary g in every turn. With dⱼ the number of neighbouring bonds put

    Q_A(g) = Σₐ (2−dₐ sin²g) Xₐ
           + Σ_b [(2−d_b) X_b + Σₐ∼b Tₐ† X_b Tₐ].

The swap braid gives Tₐ X_b Tₐ† = T_b† Xₐ T_b + cos²g (X_b−Xₐ). As in the [end calculation](../calibration/INVARIANT.md#why-both-ends-matter), conjugation by A leaves the opposite turn at each b, taking a missing neighbour as identity. The bare coefficients become 2−dₐ and 2−d_b sin²g. Thus A Q_A A† = Q_B and [Q_A(g), U(g)] = 0. Differentiate and compress to any single eigenspace of U. The commutator containing Q_A′ vanishes there because U is scalar there. The remaining equation says that Q commutes with the compressed U′ and hence with P.

At π/4, A D A† = g(H_A+H_B)/2. Apply the [open sign bounds](../calibration/INVARIANT.md#why-both-ends-matter) to Q_B, undo A and keep the equal-phase blocks. This proves at any filling

    (4−2√2) P/g ≤ Q ≤ (4+2√2) P/g.

The two readings have the same zero space. A formal joint filter Z with Z² = g P⁺ Q/(4+2√2), using the inverse on the support and zero on the kernel, is a positive contraction and gives Z† P Z = g Q/(4+2√2). Implementing it would require a supplied joint spectral calibration of both readings. The bounds themselves require only the two calibrated comparisons. They establish neither a rest energy nor a breakup threshold.

Run `.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_04/test_paired_duration.py` from the repository root.
