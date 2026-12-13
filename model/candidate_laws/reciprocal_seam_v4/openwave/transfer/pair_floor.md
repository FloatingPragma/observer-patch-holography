# What does it cost in phase to separate a moving pair?

**Two three-upper comparisons isolate a pair frequency.** On the calibrated low branch, the moving pair lies below the nearest independent two-single frequency at the same translation phase. The gap persists when either single can use either branch and the frequencies are read modulo a turn.

| Receiver speed in links per sweep | Translating gap | Gap at the same momentum |
|---:|---:|---:|
| .5 | .00230743 to .00233178 | .00248753 to .00251273 |
| .4 | .00088653 to .00089248 | .00092707 to .00093315 |

The units are radians per seven-count sweep. The first column of gaps lets the singles choose their own minimizing momenta. The second keeps their total cell momentum equal to the pair's. Neither determines work or absolute rest energy.

[Binary records](action.json) · [Calculation](pair_floor.py) · [Intervals and one extra stop](pair_floor.json) · [Checks](test_pair_floor.py) · [Native replay](action_test.py)

## Cancel the triple and one spectator

Use the [two-speed experiment](action.md) on the Level 202 guide of release `20261203-electric-seams-v1`, radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies geometry and priorities. The launches, quadrature settings, alignment and terminal tests are simulated follow-ups. At home the observers are 1374903965, 1374903280 and 1374902858. Two links along they are 1374903963, 1374903259 and 1374902857. Each counts continuing reports from release, including waits. Read on fresh copies at release and after m = 4 or 5 sweeps. Set v = 2/m. This compares successive receivers. No single moving observer is assumed.

At the same speed use a common triple T in two comparisons, one with a single and a pair (12), the other with three singles (111). The spectator single has the same mode in both. The [finite cones](action.md#a-direct-same-inventory-test) keep each split amplitude factored at these outputs. For each comparison use the [four weighted probabilities](duration.md#the-records) to read P, half the phase change on translating the launch readout, and L, the phase change per sweep from home at launch to the translating output. The launch weights account for the distinct normalizations.

For group j use site momentum pⱼ and sweep phase Eⱼ with translation and sweep multipliers exp(2ipⱼ) and exp(−iEⱼ). Set Fⱼ = Eⱼ−vpⱼ. Subtraction eliminates the triple and the spectator single,

    x = P₁₁₁ − P₁₂ = p₂ − 2p₁,
    y = L₁₁₁ − L₁₂ = 2F₁ − F₂.

The supplied [low family](action.md#the-effective-lagrangian) minimizes Fⱼ at pⱼ = asin(jv/√(4−v²)). Thus y measures a separation threshold in this translating convention. Each stock can carry an arbitrary common price without affecting it. To infer the second gap use just the calibrated single dispersion and its stationary momentum

    e(q) = π/2 − 2 asin(cos q / √2),       k = asin(v/√(4−v²)).
    p = 2k+x,       E = 2e(k)+vx−y.

Here p and E are the pair's inferred momentum and frequency. E uses uniform amplitudes at fixed stock as the zero of phase. The pair dispersion enters the launch design and independent test. The inversion uses the single calibration.

## Check the extra turns

The m-sweep return by itself leaves E ambiguous in steps of 2π/m. A new simulated comparison keeps the same launch and asks the home triplet again at seven counts. For each split divide the complex home cross term after one sweep by its launch value. Its argument for 12 minus that for 111 is E−2e(k). This keeps the negative sign on the sweep phase of T. The test uses one aligned sweep, whose home predecessor cone still fits inside the launch bins. Its two differences lie in [.0077933,.0078917] and [.0028543,.0028839], agreeing with vx−y. All the other m-fold choices miss by over a radian on the circle. Absolute whole turns per sweep remain invisible.

## Compare every independent split of the two uppers

Use the repeated alternating interior with two independent single modes. Each has q in [−π/2,π/2] and frequency e(q) or π−e(q). Matching translation requires q₁+q₂ = p modulo π. Since 0 < p < π/2 here, every allowed sum has magnitude at least p. Evenness, monotonicity on the positive half and convexity of e imply

    e(q₁)+e(q₂) ≥ 2e(p/2) = B.

Equal momenta attain B. Two high frequencies sum to at most 2π−B and at least π. Mixed sums lie in [π/2,3π/2]. Here 0 < E < B < π/2. Thus the exact distance on the circle to the independent spectrum at this momentum is

    B−E = y + 2[e(k+x/2)−e(k)]−vx.

This increases with x > 0 because e′(k) = v. The interval calculation uses that monotonicity. Without the translation comparison two low singles at opposite momenta can give the same frequency E. At zero speed even the fixed-momentum gap closes.

## What is stable?

The [exact pair family](../../research/strings/README.md#finite-relative-norm) at these momenta is localized in relative position. For t = (1+m+√(m²−5))/2, the fraction with at least 64 intervening vacancies is

    [t²(t−1)² / ((1+t²)(1+(t−1)²))]³².

This is below .0078 and .0561 respectively. A packet confined to nearby modes keeps the corresponding averaged fraction at all aligned sweeps on the infinite continuation. As v tends to zero this low family spreads. The [compact high pair at zero momentum](../rest_reference/pair_inertia.md) is a different branch. The finite experiments test local ratios on the prescribed preparations. They do not establish the entire spectrum or lifetime of their truncated packets, assign a particle identity or convert phase into physical energy.

The intervals allow 5 × 10⁻¹¹ absolute error per probability and 10⁻⁸ per launch weight with the stated mode, position and timing calibration. These are resolution requirements. Widening the original probabilities to 10⁻⁹ still leaves both circular gaps positive on this lift. At 10⁻⁸ the faster interval includes zero.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
.venv/bin/python -B -W error -m "$p.pair_floor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_floor" "$p.action_test" "$p.test_duration"
~~~
