# Four separated signals with both total momenta zero

**The four central receivers measure a beat of +.54485750 radians in one sweep on the lower branch and −.54485750 on the higher branch.** The two arms have exactly equal sums of sine energies. Their total translation phase and their total sine momentum both vanish. Any assignment of the joint mode phase from these three totals alone would give zero beat.

[Terminal frequencies](reflected.json) · [Calculation](reflected.py) · [Independent replay](test_reflected.py) · [Two-window comparison](equal_energy.md) · [Sine variables](shell.md)

## Preparation and support

Use the [same Level 202 guide](pair_inertia.md#a-direct-comparison-on-the-guide), radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Its geometry and order come from the archive. All following comparisons are calculated follow-ups. Put four neutral uppers in vacancies with zero electric readings. Each occupies one five-site window. The last two carry the reversed momenta of the first two.

| Start index | Central holder | Two sites farther |
|---:|---:|---:|
| 640 | 1374904047 | 1374904034 |
| 1400 | 1375124719 | 1375124714 |
| 1024 | 1375516535 | 1375516520 |
| 1784 | 1375182025 | 1375182024 |

Enrol all 2,048 links. Supply the [inverse alignment and forward analyser](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts), each 40 layers outside the observation interval. One native sweep takes seven continuing counts on each holder, including waits. The initial windows have at least 372 links between their closest sites. Even through all 87 layers no upper reaches an end or another upper. The four propagations therefore factor on each arm. The tests check disjoint supports at every layer using the native priorities and independent ordered-mode amplitudes.

## Two ways to divide the same totals

Use the [same normalized five-site modes](equal_energy.md#same-clock-and-receiver) on one branch throughout a trial. Set a = acos(1/8)/2, x = acos(29/63)/2, b = a+x and c = a−x. In table order assign the link phases

    A = (a, a, −a, −a),     B = (b, c, −b, −c).

For each of the six signed modes a separate uniform-reference comparison reads the two-link translation K = 2p and temporal phase W(p). Use P = 2 sin p and ℰ = √(4+P²). Each pair p, −p cancels both K and P exactly. The [two-window identities](equal_energy.md#what-is-equal) give ℰ(a)=√23/2 and ℰ(b), ℰ(c) = (√23 ± √(34/63))/2. Thus both arms sum to 2√23, with the same sign if using signed energies. The low W(p) is strictly convex in ℰ over these settings and the high phase is π−W(p) for that low W. Both are even in p. Hence reflection doubles the original beat, with opposite signs on the two branches.

## One coincidence test

On fresh trials prepare the normalized coherent sum A+zB with z = 1, −1, i, −i. Retain each squared norm N_z since the preparations overlap. Count all attempts. At release and after one sweep ask whether **all four central holders report an upper**. At release also measure the translated coincidence in the last column. Each central output depends only on predecessors inside its own aligned five-site window.

For event probabilities p_z form C = Σ conjugate(z) N_z p_z / 4. This gives the cross product of the two event amplitudes. The translated-to-central ratio at launch is one. Minus the argument of the late-to-early central ratio gives the beat. For a control compare B with (c,b,−c,−b). Its beat is zero on both branches with |C| above .000828. An arm mark instead gives a mixture independent of z, with normalization 2 and zero cross product. No phase is recoverable in that control.

For exact mode settings the smallest |C| exceeds .000810. Absolute errors .00001 per probability and .000001 per squared norm change C by at most .000021 since Σ N_z = 8. The two-stop phase error is below 2 asin(.000021/.000810) < .052 radians. A preparation error δ per link phase can spoil equality between arms by up to 16δ in either momentum sum and 8δ in energy magnitude, using |dℰ/dp| ≤ 1. A test with such errors needs a sensitivity bound for the proposed phase assignment.

The result concerns **local mode multipliers**. The finite windows can spread. The experiment uses supplied coherent preparation and alignment and involves no collision. It does not establish sharp whole-packet energies, exclude a phase that depends on the distribution among modes or fix an absolute rest energy.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.reflected"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reflected" "$p.test_equal_energy"
~~~
