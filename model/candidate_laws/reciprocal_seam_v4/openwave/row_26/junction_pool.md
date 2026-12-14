# One terminal pair reading estimates the conserved junction score

**A positive lottery over waiting times suffices.** For every colour input on the [Level 4 junction](junction.md), five times the pooled odd frequency estimates the conserved part of the five-contact score within **1.2 × 10⁻⁹** before sampling error. The detector uses one pair at a time. It takes more continuing records than the four-stop reconstruction.

[Tickets and simulated results](junction_pool.json) · [Exact operator and native checks](test_junction_pool.py) · [Gap proof](junction_gap.md)

## 2a · The trial

Use the six holders, exterior and three-count sweep of the [same release](junction.json). The local record origins are aligned at release, including waits. For each fresh trial draw two independent settings.

1. Choose a waiting age n from 0 through 210 complete sweeps. Its probability is ticket[|n−105|]/2⁵¹. The ticket counts are positive integers summing over the ages to 2⁵¹. The mean wait is 105 sweeps. A uniform 51-bit draw implements this distribution.
2. Choose one of the five visits with probability 1/5 each. The first count visits 481–483 and 291–290. The second visits 483–480 and 290–481. The third visits 483–482. On the chosen pair report the exchange sign immediately before its visit. All earlier visits proceed unmeasured. The last possible visit is count 633.

Each selected pair can instead give the [nine outcomes](first_replies.py) resolving the six even and three odd directions. Keep all answers. The measurement settings, pair analyser and repetitions are supplied. No phase reference between different ages is required.

| Launch in holder order 291, 290, 481, 483, 480, 482 | First sweep sign sum | Five times pooled odd rate |
|---|---:|---:|
| 211323 | 2.250 | 1.78408562 |
| 312312 | 2.250 | 2.32498927 |
| 111222 | 1.125 | .81363362 |
| 221211 | 1.125 | 1.58795225 |

These probabilities come from simulated launches with the registered gates. They agree with the independent short reconstruction to within 10⁻⁶. Sampling the three counts uniformly and choosing uniformly among each count's active contacts misses all four scores by more than .005. The correct count weights are 2/5, 2/5 and 1/5.

## 1 → 2a · Why this works for every input

Let D be the sum of the five odd projectors pulled back to the sweep start, each through the preceding gates only. Simultaneous disjoint gates commute with the other's projector. Write R(X) = U†XU for one sweep and Π for the projection retaining matrix elements within each equal-eigenvalue block of U. Then D∞ = ΠD is the infinite sweep average. The measured operator X = ∑ₙ pₙ Rⁿ(D) obeys ΠX = D∞ because the probabilities sum to one.

The tickets were found by minimizing the maximum absolute cosine response of a symmetric age distribution at numerical sweep differences seen by D, then rounding to integer tickets. The proof requires neither that search nor its numerical spectrum. The test computes X by integer polynomial evaluation in the six-holder permutation algebra. Each gate pullback introduces a factor two in the denominator. The trace Gram gives the exact squared Hilbert–Schmidt norm of RX−X. The [full-space gap](junction_gap.md) gives

    ‖X−D∞‖₂ ≤ 4000 ‖RX−X‖₂ < 1.2 × 10⁻⁹.

This bounds the expectation error on every normalized input, including coherent superpositions and reduced preparations. Error ε in the measured pooled odd rate adds 5ε. The exchange contribution in radians per sweep is π/2 times the score. There is also a common electric cost on this fixed guide.

## An independent calibration of the entropy slope

Reuse the [triple bias](prompt_balance.md) p₀ = .2238760453. With probability 3p₀, prepare the six colours independently maximally mixed. Otherwise draw one of the [twelve rays](../consensus/volume_response.py) uniformly and give **all six** the same ray. Discard the branch and ray labels. Both preparations are stationary under every exchange. The common-ray pair average is the even projector divided by six, as the test checks. Thus every timed pair has probability (1−p₀)/6 in each even channel and p₀/3 in each odd one. This reproduces the pair bias and does not assume the five-holder reference extends to six.

Let H be the Shannon entropy in nats of the **nine** outcomes conditional on the two settings, averaged with the lottery. For a mixture from this reference to any launch, with derivative at zero mixture fraction,

    δH = s δ⟨X⟩/5,      s = ln[(1−p₀)/(2p₀)] = .55007253…

This follows by differentiating the probabilities within each sign. Recording only a binary sign would change the slope. At the reference ⟨X⟩ = ⟨D∞⟩ = 5p₀ exactly. Substituting δ⟨D∞⟩ in the formula costs less than 1.4 × 10⁻¹⁰ nats per unit mixture fraction before sampling or calibration errors. At finite mixture the linear prediction exceeds the entropy change by the average relative entropy of the measured distributions to their references.

**2b · Scope.** The result links local conditional entropy to a conserved exchange reading on this junction. It supplies neither a spatial stress calibration nor independent proper areas or volumes. A waiting age is defined by the named holders' records.

Run `.venv/bin/python -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_junction_pool model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_junction_gap` from the repository root.
