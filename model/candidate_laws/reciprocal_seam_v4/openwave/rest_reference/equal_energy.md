# Equal sine energies, unequal phases on two separated signals

**Two preparations have the same total translation phase, the same total sine energy and the same two neutral upper reports. The observers measure a relative phase of .27242875 radians after one sweep.** Using the sum of those sine energies to generate time translation predicts zero for any common conversion factor. The test uses the two separated signals on both arms. No formation or breakup is needed.

[Calculation](equal_energy.py) · [Frequencies](equal_energy.json) · [Exact identities and native replay](test_equal_energy.py) · [Four-window test](reflected.md) · [The sine variables](shell.md) · [Earlier split action](../transfer/shell.md#why-the-energy-question-remains-open)

## Same clock and receiver

Use the [two distant windows](pair_inertia.md#a-direct-comparison-on-the-guide) of the aligned Level 202 guide. Place a single neutral upper in vacancies on 640…644 and one on 1400…1404, with zero field. Both signals use the same branch of the registered release. Apply the inverse alignment before the flight and the forward analyser after it. Each takes 40 disjoint layers outside the timing comparison. Every holder counts seven continuing records from release for one sweep. Even allowing all 87 layers, neither packet can meet the other or an end.

On each five-site window use the [single-upper mode](../calibration/INERTIA.md) truncated to the aperture. For link phase p use amplitudes proportional to

    exp(ipj) σʲ √[1 + σ(−1)ʲ d],    d = sin p / √(1+sin²p),

where j = 0…4 and σ = +1 on the low branch or −1 on the high branch. A central detection after the aligned sweep has every predecessor inside the prepared window. Thus the local phase follows the exact mode even though the whole finite window can spread. This is the same balanced single-particle gate used for the [charged phase comparison](local_force.md#why-this-measures-a-branch-curvature) after dropping its common phase. The inventory and clock calibration differ from that other experiment.

Take a = acos(1/8)/2 and x = acos(29/63)/2. Compare

    A = (a, a),       B = (a+x, a−x).

Each entry supplies p for one of the two signals. On fresh copies prepare the normalized sum A + z B at z = 1, −1, i, −i. Both alternatives are coherent. They overlap, so retain each squared preparation norm N_z. Ask whether **1374904047 and 1375124719 both report an upper**. Use the same two holders at release and after the sweep. On separate launch copies also ask the same question two sites farther on at 1374904034 and 1375124714.

If the joint event amplitudes are r and s, its probability is |r+zs|²/N_z. Thus C = Σ_z conjugate(z) N_z Pr(z)/4 is conjugate(r)s. Keep all misses. The translated launch ratio is 1. Minus the argument of C_after/C_before is the phase of B relative to A. The two centres are fixed, so no motion of the detector enters this temporal difference.

| Comparison | Smallest magnitude of C | Temporal phase per sweep |
|---|---:|---:|
| Lower branch | .072542 | +.272429 |
| Higher branch | .011179 | −.272429 |
| Exchange the two unequal momenta between the windows on the lower branch | .067363 | 0 |
| Same exchanged control on the higher branch | .012303 | 0 |

In the controls use B in the first arm and its exchange in the other. The comparison still resolves the interference. On separate copies prepare A and B with orthogonal arm markers, retaining both records. This new preparation has squared norm **2 at every setting** before normalization. Its rates are (|r|²+|s|²)/2 at every z. Using its own weights gives zero contrast and no phase reading. Separate one-window controls measure the translation and sweep phases with a uniform reference. The [native replay](test_equal_energy.py) starts from the ordered wave formula and propagates the original priority schedule with both alignments.

## What is equal?

Use K = 2p for the phase of a two-link cell. In the [sine chart](shell.md#what-relation-does-the-registered-exchange-obey) the momentum is P = 2 sin p and the energy magnitude is ℰ = 2√(1+sin²p). These are twice the [earlier neutral chart](../transfer/shell.md#three-ways-to-read-the-same-mode) values for a single upper. Keeping the same branch on both arms makes any common energy sign immaterial to equality.

| Sum over the two signals | A | B |
|---|---:|---:|
| Translation phase K | 4a | 4a |
| Sine energy magnitude ℰ | √23 | √23 |
| Sine momentum P | √7 | √46/3 |

Indeed ℰ² = 6−2 cos(2p). The two energies in A are √23/2 each. In B they are (√23 ± √(34/63))/2. For momentum the sum in B equals 4 sin a cos x. **The sine momentum sums differ.** This is a fixed-receiver comparison of time translation. There is no claim of a momentum-conserving reaction or a collision.

The nonzero beat follows even without a numerical phase calculation. On these momenta the measured low phase is

    W(p) = 2 asin[ℰ(p)/(2√2)] − π/2.

The inverse sine is strictly convex on this positive interior interval. The unequal split in B must have a larger phase sum than A. Each W lies between 0 and π/2, so the difference cannot vanish modulo 2π. The high phase is π−W and reverses the sign.

This excludes assigning the mode phase by adding the two ℰ values with a common scale, even allowing a common offset per stock or per signal. The two arms also have identical total K, so a common phase linear in K cancels. Could one linear drift term proportional to P account for the beat? Both branch experiments have the same signed change √46/3 − √7. One common drift coefficient would give the same phase modulo 2π. The measured beats differ by .54485750 radians. A separately chosen drift for each branch is outside this test.

The comparison leaves open a different time generator, an independent work comparison and the energy accounting of actual interacting particles. It measures local mode multipliers. It does not assign a sharp total energy to an entire truncated packet or a rest price to a baryon.

## Precision and replay

At exact mode settings, absolute probability error ε and squared norm error η give an error at most 2ε + η on C, since Σ N_z = 8 and measured probabilities are at most one. With ε = .00001 and η = .000001 the angular error across both stops is below .004 radians in every row. This is a precision target. The equal-energy construction is exact at the supplied settings. If each p has error δ, then |dℰ/dp| ≤ 1 bounds the unwanted difference in totals by 4δ. A physical exclusion with imperfect settings would need to bound the conversion factor and charge this difference and any preparation errors to the test.

Release `20261203-electric-seams-v1`, Level 202 radius 13,952, seed 2026120202. The [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [guide](../slice202/guide.json) SHA-256 is `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The archived route supplies the order. Launches and terminal readings are simulated follow-ups.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.equal_energy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_equal_energy" "$p.test_shell"
~~~
