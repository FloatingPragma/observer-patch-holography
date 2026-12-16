# What can the exterior learn before the observers compare?

**A single end pair can weigh the change in the source over repeat trials.** Even pooling both ends, four earlier signs and any final joint measurement leaves more than 12.24% error in deciding whether an individual trial gave the largest class. An [independent exterior letter](blind_bins.md) can still supply the required conditional entropy.

[Exact effects and bounds](outside_centre.py) · [Certificate](outside_centre.json) · [Replay with the actual B turn](test_outside_centre.py)

## 2a · Weighing the source

Use the [five-sign experiment](four_words.md) at entry 1235 of Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups with supplied repeat preparations and sharp sign analysers. Measure 23 and 45 before B, then 12,34,56 one continuing write later before A. Keep all branches and the coherence within each sign. The terminal letter measurements follow the signs before A.

Use the [four matched directions](crossing_bit.md) with equal exterior 1256 within a pair at each unprobed appointment. Let e and o be changes in letter equality and odd sign on terminal 12. They are compatible on one copy because equality implies even sign. Let r be the change in the probability of two upper letters on 1256. With b and c the changes of unprobed odd rates on 23 and 34, exact restriction of the measured effects gives

    2e = 8c − 5b,      4o = 13b − 20c,      r = c − b,
    ΔQ = 53e + 42o = −(24o + 106r)/7.

The same identities hold at 56. Compare with [exchange on fresh copies](../row_23/fold_action.md).

| High minus low on the [matched arms](exterior_pair.md) | e | o | r | Predicted ΔQ |
|---|---:|---:|---:|---:|
| F | .025092869447 | −.031366086809 | .006273217362 | .01254643 |
| −V₀ | 0 | 0 | 0 | 0 |

Absolute error ε on each contrast costs at most 95ε on the first estimate. At ε = .00005 it separates F and the control. Omit the two crossing measurements before B and even the full terminal exterior agrees. The interrogation makes the difference visible.

## 2a · Which records can extend the class?

First withhold both crossing records. Allow **any** measurement on terminal 1256. The sharp 12 and 56 answers can be retained since their sectors are orthogonal there. No access to the 34 answer or to the class C is allowed.

For sign word j use the ordered product Kⱼ of its five projectors. B contributes only a scalar phase after its two signs. At the uniform three-upper reference put Tⱼ = Tr₃₄(Kⱼ Kⱼ†)/20, retaining the exterior coherences. The conditional exterior matrix τₐ is the sum of Tⱼ in class a divided by its probability. For any common event D with 0 ≤ D ≤ I let pₐ = tr(D τₐ). For all [10,080 qualifying score assignments](exterior_bins.md),

    p₀ − p₂ − p₃ ≤ 31/80.

To check this, maximize the trace against τ₀ − τ₂ − τ₃ by accepting exactly the positive eigenspace. The matrices tⱼ = 20480 Tⱼ are integral. Sum them in class 0 and subtract four times the sum in 2 and 3, then divide by 10240. All characteristic factors before division are monic linear or quadratic. The certificate bounds each positive root from above by integer square root rounding within 10⁻⁹ in those integer units. For the [original grouping](four_words.md) the stronger inequality τ₂ + τ₃ ≥ (6/5) τ₀ follows from the nonnegative coefficients of the characteristic polynomial of the negative residual. The residual rank falls from 14 on the combined support to 13, so the factor is sharp.

For uniform conditional outputs of sizes 4k,2k,k,k, choose D outside the union of the intended supports for 2 and 3. Its probability in 0 is at least 1/2 and in 2 and 3 is zero. This is impossible. With total variation error at most δ per conditional law, 1/2 − 3δ ≤ 31/80 forces δ ≥ 3/80. The stronger original inequality gives δ ≥ 3/16.

## 2a · Can the exterior recover the class itself?

Now keep **all four** signs touching the exterior, including 23 and 45. Each history leaves two possible indices i and i+2, where the 34 bit of i is zero. If they disagree on membership in class 0, the minimum contribution to the total error is

    tr Tᵢ − tr (Tᵢ − Tᵢ₊₂)₊.

This follows from the same positive-eigenspace rule. Sum over differing histories without selecting trials. On the uniform reference, all 532 possible class-0 sets give error above .12241116. The original and [second grouping](exterior_bins.md) give lower bounds .13232233 and .16098349. This one-copy bound concerns recognition of C. Producing the [seven-bit letter](blind_bins.md) requires no such decision.

## 2b · Scope

The two receivers can compare their records and the change in conserved exchange. Interpreting that comparison as a boundary of a physical region still requires independently calibrated distances and a response when the source moves inside the region.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.outside_centre` from RER.
