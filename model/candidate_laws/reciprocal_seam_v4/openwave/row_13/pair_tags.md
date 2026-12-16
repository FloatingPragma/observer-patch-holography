# Three distinct answers at an opening

**2a · On every successful [count-nine opening](tagged_open.md), the three separated groups can return three different colour answers.** Each uses the same detector, without knowing its rank or the other answers. Every group alone sees nine equally likely names. Copying an extra internal record preserves those frequencies and the three exchange signs but violates the joint prediction on **one third** of successes.

[Exact count](pair_tags.json) · [Calculation](pair_tags.py) · [Checks](test_pair_tags.py)

## What the holders compare

Use the same simulated Level 202 r7904 follow-ups, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep either original low pair N or P, parked companion 1557807087 and faces, fixed exterior, all seven visits and waits. After nine continuing records from release, 1557804672 and 1557806848 report vacancies. Require three occupied triples separated by those gaps, each with two positives and an even exchange sign. Use the supplied common colour chart and a joint terminal instrument **within each group**. All attempts count.

On colours indexed modulo three put ω = exp(2πi/3). For name (i,t) in the three by three grid take

    v = (|i+1⟩ − ωᵗ |i+2⟩)/√2,     effect = (2/3)|vv⟩⟨vv|.

The nine effects sum to the even projector. Summing over t removes the cross terms between the three symmetric basis vectors on the two included colours. Each diagonal colour appears twice with weight 1/2 and each symmetric unequal pair once with weight 1. Odd is a separate failure. This can replace the original terminal sign question. The new effects resolve that question destructively.

Compare the three names. They must all differ, and their coordinate sums cannot **both** be zero modulo three. Each of the 432 allowed ordered triples has probability 1/432 conditional on success. Equivalently the first two answers exclude their own names and the third point on their line, leaving six equally likely choices for the last.

Using the [original four-probe records](tagged_open.json) gives lower bounds of **6,189 N and 4,237 P per million launches** with no intermediate observation. With the original coarse launch record and the same charge pattern required at nine, the bounds are **643 and 427**. These include four times the original numerical tolerance of 10⁻⁸, before detector error. No colour names are read at launch. On the unmonitored preparation the copied control thus gives over .0014 forbidden triples per attempt on either inventory. Absolute errors below .0007 in each joint frequency separate the two ideal predictions.

## Why it works and why nine names

For every successful layout the [three-even singlet](tagged_open.md#2a--can-the-groups-now-be-independent) is one-dimensional. An explicit representative is two alternating colour triples, one positive from each group per triple, symmetrized within each group. On testing the three pairs against squares of vectors x,y,z its amplitude is proportional to det(x,y,z)². Thus repeated names give zero. Expanding the determinant squared and counting powers of ω gives squared norm 18 for the unnormalized representative and the [integer table](pair_tags.json). In particular the twelve lines of distinct grid points give zero.

For the control, after the even flags copy each unordered colour pair to an unread register in the normalized symmetric basis. This keeps the flags and all single-group statistics since each pair has the uniform symmetric marginal. In the determinant polynomial sum squares separately for the different unordered-pair words instead of adding their amplitudes. Repetitions now occur with probability 1/4 and three distinct collinear names with probability 1/12.

Nine is minimal for a common fixed pair measurement with no communication or correlated apparatus and a guaranteed distinct name for each even pair on this ray. If a name can never repeat, every vector in its effect's range must have zero contraction with itself in the first two slots of the ray. Write the vector as a symmetric three by three matrix A. The remaining contraction is proportional to the conjugate cofactor matrix of A, by the two alternating tensors. Thus all its two by two minors vanish. Any nonzero A is a square, and two independent squares have a rank-two sum. Each such effect therefore has rank one on a square. Transposing the second factor preserves that rank but takes the sum to (I + |Ω⟩⟨Ω|)/2 of rank nine, with Ω the unnormalized equal-colour sum.

This detects jointly constrained terminal colour answers despite rearrangement. A prearranged classical table could also return distinct names. No individual trajectory, repeated private name, breakup threshold or mass follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.pair_tags"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_tags"
~~~
