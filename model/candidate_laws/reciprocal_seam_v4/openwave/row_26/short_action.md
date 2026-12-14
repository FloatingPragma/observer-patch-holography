# Can a more complete record supply the missing stress normalization?

**Even one full colour answer from each of the six holders is too short for the proposed phase calibration on an additional stationary preparation.** Two sources have identical local scores, pressure and mean phase. Changing which colours can carry the second source raises a necessary record size from 32 to 1,120 possible answers per setting. A further test using all three colours requires over 963 million answers. These bounds apply to the specified conversion of ordinary exposure to physical stress. They do not select the correct conversion.

[Calculation](short_action.py) · [Receipt](short_action.json) · [Independent checks](test_short_action.py) · [Stress calibration](angular_area.md) · [Earlier five-holder bound](stress_scale.md)

## 2a · One launch and one comparison of logs

Use the [six-holder guide](six_radii.md), release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index 288–291–290–481–483–480 from 0. Keep the exterior fixed with equal-charge colours. A serves 12,34 and B serves 01,23,45. Count continuing records including waits. These are calculated follow-ups with supplied preparations, bases and equivalent fresh copies. Subtract the common electric phase.

Use the same register on two preparations U and W. On the uniform reference I/729 take the entropy slope toward U **less** the slope toward W. This equals the derivative along U−W. One can mix each arm separately with the reference, withholding the launch label. No extrapolation to a large signed perturbation is needed.

On independent copies the [four-basis repeat](one_visit.md) gives odd rate p = 3−4 Pr(repeat). In the table the rates are on 01,12,23, with 34 and 45 mirroring 12 and 01. W always has zero odd rates. P is the sum of sweep-mean longitudinal pressures. K is the [mean integrated phase per sweep](stationary_action.md). All changes are per unit mixture fraction.

| U | Repeat probabilities | ΔQ | ΔP | ΔK | D₃ |
|---|---|---:|---:|---:|---:|
| Alternating marker | 2/3, 3/4, 2/3 | 4 | 2 | π/2 | 146 |
| Signed colour sums | 2/3, 3/4, 2/3 | 4 | 2 | π/2 | 146 |
| Two antisymmetric triples | 3/5, 3/5, 3/5 | 48/5 | 18/5 | 3π/2 | 1872/5 |

**First test within the original arms.** With one colour 2 among five of colour 1, use the signed marker amplitudes v = (1,−1,−1,1,1,−1)/√6 and the uniform amplitudes b. The difference of their projectors equals four times the outer change plus twice the inner change of [the original experiment](six_radii.md), with each change relative to dephasing. The integer test checks every entry. Thus any one instrument that gives the required slopes on those two arms also has to give their linear combination. It need never be applied to v or b.

**Additional held tests.** Require the same identification on the following additional stationary inputs only if they belong to the physical source class. For each use W = 111111. Local colour frequencies in the preparation basis distinguish the two positive marker tests statistically. Colour 3 has probability zero on v and 1/3 on the signed sums by colour permutation symmetry.

* For each population pattern of the three colours form vectors on the words of that pattern. For colour c, a word has amplitude proportional to the sum of the signs of v at its sites carrying c. Pool uniformly over an orthonormal basis of the combined spans. The calculation constructs the projector in each pattern with M words as the sum of the outer products of those integer vectors weighted by 5/(6M n_c), omitting absent colours of count n_c = 0. It checks idempotence and total rank 35. A acts as identity and B as −i on this space.
* Choose uniformly one of the ten unordered partitions into two triples. On each triple superpose all six orders of 123 with permutation signs and equal magnitudes. Keep no partition label. This mixture is invariant under every permutation and the check gives a normalized rank-five projector. A pair lies in the same triple with probability 2/5 and is then odd with certainty. Across triples the two colours are independent uniform, with odd rate 1/3. This gives p = 3/5.

## 1 · An exact bound for an arbitrary complete register

Let U be a normalized rank-d projector. For one fixed instrument write f,g,p for its complete word probabilities on U,W,I/729. Every adaptive history on one launch with fresh independent apparatus is linear in the preparation when all runs are retained. Hence p ≥ λf entry by entry for λ = d/729. An independent setting may be retained and conditioned on. Include all other recorded randomness and every failure. Do not supply a second copy, a correlated label or a detector chosen according to the arm.

For M ≥ 2 possible words the entropy slope h in nats satisfies

    h = Σ (gᵢ−fᵢ) ln pᵢ ≤ ln[(M−1)(729−d)/d].

To prove it, choose a largest bin p₀ and set y = 1−f₀. Then h ≤ Σ fᵢ ln(p₀/pᵢ). The largest-bin term vanishes, p₀ ≤ 1−λy and pᵢ ≥ λfᵢ. Maximizing the remaining normalized entropy over M−1 bins gives

    h ≤ y ln[(M−1)(1−λy)/(λy)].

At y = 0 use the continuous value zero. The derivative is the logarithm minus 1/(1−λy), positive up to y = 1 for all ranks here since λ ≤ 35/729. This proves the bound even after averaging over independent settings. It also applies to a finite quantum output of dimension M by measuring in an eigenbasis of its reference for this first derivative.

**Sharp control for one direction.** Test membership in the positive support. On failure return the common bin. On success return a uniform label among the other M−1 bins. W is orthogonal to that support. This attains equality. Coarse-graining away the random label removes ln(M−1) from the slope without changing the preparation. Consequently passing a size test would give no evidence that the detector randomness belongs to the physical bulk entropy. The alternative bound h ≤ H(f)+ln(729/d) tests this directly on the positive arm.

## 2b · What the duration hypothesis costs

Use the flat ball kernel with reference radius 3L, sites at the [trial positions](angular_area.md), energy α per unit q and no omitted response. The required slope is πLαD₃/18. If ordinary duration exposure measures the complete longitudinal trace, the original inner and outer tests force Lα = π/8. This predicts h = π²D₃/144 independently of the proposed replacement register.

| Contrast | Required h | Maximum with 729 words | Minimum words at this h | Upper bound on Lα with 729 words |
|---|---:|---:|---:|---:|
| Marker | 10.00668 | 13.18060 | 32 | .51726 |
| Signed sums | 10.00668 | 9.57742 | 1,120 | .37586 |
| Two triples | 25.66097 | 11.56565 | 963,051,998 | .17700 |

The tests bracket the thresholds using rational arctangent and exponential series. The triples comparison also requires at least **29.83 bits of entropy** on the positive arm. For M = 729 a combined uncertainty below .429 nats per unit mixture fraction still excludes the signed-sums calibration. With uncertainty ε in the required h use h−ε in the size test. The original two marker arms alone exclude any single answer among nine per setting, even with a different analyser, since their combined slope would miss by over 1.33 nats.

A full six-colour snapshot means one ternary answer per holder, at most 729 possible strings. Longer histories, more physical degrees of freedom, a different reference or a different action variation require separate checks. Actual transfer to [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) requires an independently identified bulk register and proper regions, physical clock and stress calibration, including work outside the measured colours. This bound constrains that search without assigning an observed curvature.

~~~sh
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$mod.short_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_short_action"
~~~
