# How far apart are the two replies at count 60?

**At both incoming rates the two occupied addresses lie farther apart on average under registered v4 than under the free fermion control.** This remains true when moving either end of the path cannot affect the reading. The comparison uses the last stop of the [Collider run](HEADON.md) throughout. It requires no estimate of the closest approach.

[Collider records](headon.json) · [Calculation](shift.py) · [Report](shift.json) · [Extension test](test_shift.py)

## Two comparisons with the same detector

Use the same preparation, five-layer calendar, vacancy-sensitive occupancy detectors and exclusion in both arms. Inward launch centres are path indices 15 and 28. Each holder counts continuing records from release including waits. Define the incoming closing rate by the decrease in mean gap from count zero through count five divided by five. Both dynamics agree on it. It is a relative rate in links per count.

At count 60 sort the two replies x < y. Limit each address to the initial support interval [12,31] by replacing every smaller index with 12 and every larger one with 31. Subtract the resulting addresses. As a second reading count all trials with x < 15 **and** y > 28. Neither comparison drops any trials.

| Gradient | Closing rate | Mean limited gap, v4 | Free | Excess, links | Both past centres, v4 | Free |
|---|---:|---:|---:|---:|---:|---:|
| π/4 | 0.49900 | 11.42512 | 10.78645 | +0.63867 | 18.868% | 13.672% |
| π/6 | 0.36153 | 8.26323 | 7.82117 | +0.44206 | 6.495% | 4.122% |

The limited means of the left and right replies shift by (−0.36239, +0.27628) and (−0.24168, +0.20038) links respectively. Without limiting the addresses the mean gaps increase by 0.77928 and 0.48908 links. The original runs also report different widths and adjacent-pair frequencies. Dividing the excess gap by the incoming rate would assume a rigid displacement at that speed. Neither a unique delay nor an asymptotic scattering phase follows. No reply identifies which incoming upper it came from.

## Why neither comparison needs a reflection correction

The raw probability of detecting either endpoint is 0.2723% and 0.5006% at this stop. Endpoint frequency alone cannot bound an earlier reflection. Instead, keep every interior gate at its original count and allow extra initially vacant path sites at either end with local number-preserving gates on disjoint contacts. A change in sweep timing or a shortcut around the path falls outside this check.

Propagate the possible occupied sites forward one layer at a time, starting at 12–18 and 25–31. Each touched pair can pass occupancy to either end. Once a launch can have reached endpoint 0 or 43, allow a boundary disturbance there before every subsequent layer. Spread its support by the same pair rule. At count 60 this overestimate reaches only **0–11 and 36–43** inside the original path.

For the proof, compare the extended evolution with the original padded by idle vacancies. A new outer gate before any possible arrival acts on vacuum and contributes at most a common phase. Every later outer gate is a number-preserving change supported on its side. Conjugating that change forward through the remaining circuit enlarges its support only by the pairs just counted. Every such final change therefore commutes with counts on either side of each cut from 12 through 30. Those counts jointly determine both limited addresses, including ties, and the binary reading. The independent test adds nine sites per side and checks the full limited distribution for both arms and both gradients.

## Detector and sampling requirements

An absolute probability error below 0.011 per arm separates the two predicted binary readings at both gradients. For example, a per-holder error probability at most 0.0001 bounds the probability of any wrong occupancy report by 0.0044 across the 44 holders. Count malformed reports as binary failure and assign zero gap, so the mean-gap bias is bounded by 19 × 0.0044 links.

For 100,000 independent launches per arm and gradient, Hoeffding's inequality bounds the chance that any of the four measured means misses its detector expectation by more than 0.1 link by 8 exp(−200000 × (0.1/19)²) < 0.032. For the four binary frequencies and sampling error 0.006 the bound is 8 exp(−200000 × 0.006²) < 0.006. These tolerances including detector bias leave disjoint prediction intervals. This is a prospective resolution calculation on the specified preparations. The deposited numbers are computed probabilities.

From RER, after the [Collider replay](HEADON.md#independent-replay), run

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.shift
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_shift.py
