# What a count entropy bounds in the Level 202 catalogue

**The entropy of three original pair counts bounds a volume of charge comparisons.** We can compute this comparison on 115,986 six-home trees. It responds to the order of encounters. Its geometric meaning still requires an independently surveyed volume.

[Readings](tree_volume.json) · [Lookup](tree_volume.py) · [Native order reconstruction](tree_orders.py) · [Checks](test_tree_volume.py) · [Finite inequalities](MemberVolume.lean)

## 2a · The same homes on every copy

Use the [group index](collective_index.md) from release `20261203-electric-seams-v1`, Level 202, radius 13,952, seed 2026120202, shot zero. Run manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. We authenticated the native neighbour and material arrays while selecting all 885,430 indexed homes. Both endpoints must identify the same contact rank. The [order table](tree_orders.bin) retains the precedence at shared ends, including that of two quiet contacts meeting at a fork. The order agrees with every published strict versus quiet comparison in the retained groups.

Of 139,530 groups of three to eight linked repairs, we keep all 134,809 closed trees in 15,461 distinct ordered patterns. The table excludes 23 open trees and 4,698 cyclic groups. Each starting pair has a lower L and an upper U. Use the [two field panels](member_correlation.md), f=0 or −1. Re-enrol on isolated copies, hold exterior fixed and count continuing records, including waits. After one complete sweep every home reports its lower bit. These are predicted frequencies on fresh copies. No such sweep is inferred from observer 0's archived arrival dates.

For each original pair i subtract the second bit from the first to obtain dᵢ. Count the sum Kᵢ separately. Keep all trials. Define Gᵢⱼ=mean(dᵢdⱼ) without centring. For three pairs take V=√det G in units of three orthogonal unit contrasts. For k pairs use the corresponding k-dimensional content. The inverse convention gives 1/V. Neither is a volume in metres. This instrument uses the actual lower and upper inventory. The [colour ceiling](dual_face.md) has a different alphabet and reference.

## 1 · From entropy to a one-sided bound

Write uᵢ=Pr(Kᵢ≠1). Then Gᵢᵢ=1−uᵢ. The largest Shannon entropy for fixed uᵢ has probabilities (uᵢ/2,1−uᵢ,uᵢ/2). Define h(x)=−x ln x, h(0)=0, F(x)=h(1−x)+2h(x/2). If S is the mean of the k individual entropies, concavity gives S≤F(mean u). Take q on the increasing branch [0,2/3] with F(q)=S. Hence mean u≥q. The geometric mean of the nonnegative eigenvalues is bounded by their mean. Thus

    V ≤ (1−q)^(k/2),       1/V ≥ (1−q)^(−k/2).

Only use the inverse for positive determinant. For uncertain entropies use a lower bound on S. [Lean](MemberVolume.lean) checks the tangent inequality for a count and the three-axis inference given the averaged inequality, eigenvalue sum and volume formulas. It also checks the scalar moment identity below. The probabilities and remaining archive reductions are checked numerically.

Each unused contact a,b joins two independent components during this first sweep. A final charge word fixes all preceding transfers by the [tree cut argument](member_correlation.md). Thus we can propagate moments without inserting a detector. For any third bit j,

    E[abj] = E[b] E[aj] + E[a] E[bj] − E[j] E[a] E[b].

The bit j lies in at most one component. Apply the binary exchange probabilities to update all second moments. This avoids enumeration at large k. As a check, all quiet edges can stay and the k strict edges can give any combination of signs. Each such word has probability at least .49ᵏ/2^(k−1), giving G ≥ 2(.49)ᵏ I.

## Two controls

* For 115,422 of the six-home groups the mean entropy is positive. At f=0 it ranges from .37467 to .80867 nats and V from .30646 to .75806. In the remaining 564, each pair retains one lower, the entropy is zero and V is within 10⁻⁹ of one. Small independent sign biases need not give exactly one. For any k, the first bridge that can transfer has unlike endpoints with probability at least .49 and transfers with conditional probability above .49. This changes the two component totals for the rest of the sweep. Hence the sum of uᵢ is at least 2(.49)² on these active trees.
* Replace one U at a time by a vacancy. All charge-only readings above stay fixed during the first sweep. Yet the [extra exchange action](member_price.md) is positive in 416,849 of 426,536 replacements on all retained trees, in either panel. The other 9,687 leave this action unchanged. The lookup gives each excess in units of π/4 in original pair order. The [stock detector](stock_volume.md) distinguishes variations hidden by charge. The [second sweep](second_volume.md) can expose them even to the charge detector.

These data resolve a common calibration question. Even exact entropy and V can coincide at different action readings. [Keeping the labelled reports](face_meter.md) allows direct inference of action. A single orientation entropy also loses information on [isolated pairs](individual_entropy.md). No group is assigned a rest mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.tree_volume" --group 4078072624
.venv/bin/python -B -m "$m.tree_volume"
# Optional re-extraction with the full mounted archive
.venv/bin/python -B -m "$m.tree_orders" --catalogue ../large-defect-collider/docs/LSS/data/reciprocal_seam_v4
~~~
