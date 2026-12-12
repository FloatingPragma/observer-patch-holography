# How far can one receiver get before its catalogue seals?

**One ordinary catalogue lifetime is too short for the serial full-sphere charge code.** This statement grants the receiver an extra ternary reading at *every* version, including home and seal, plus one at the booked terminal appointment. On the independent offer branch at Level 202, except with probability less than $1.81×10^{-110}$, even this allowance gives every individual receiver fewer than $1.7×10^{67}$ readings. To reach the proposed quarter area on the whole sphere takes at least $3.0668×10^{122}$ ternary readings.

This is a bound on one observer's serial access under a specified policy. The [renewal rule](../../../SPEC.md#renewal-of-an-observer-record) forces the catalogue to seal. It gives **no rule that a late observer has only this lifetime**. A catalogue entry can also carry many new origin readings. Its size in bits is a different quantity.

[Original comparisons](README.md) · [Charge threshold](GEOMETRY.md#how-many-records-would-the-receiver-actually-need) · [Integer and finite tests](lifetime.py) · [Scalar implications](Lifetime.lean)

## The local clock and its appointments

Observer 0 receives an immutable home reading at version zero. At each subsequent comparison it learns all previously unknown tagged loads out to one more enrolled gateway. On a fixed finite component the farthest enrolled distance from its home is $d$. Every intervening distance occurs on a shortest path, so there are $d$ productive versions and an empty comparison at $d+1$. Including home and seal there are at most $d+2$ positions. A request to reread an existing version creates no new position. The [journal implementation](../../../engine.py#L134-L152) stores the home and the productive entries and reports the seal version separately. This counts the receiver's own comparisons. No bound on scheduler steps or elapsed proper time is needed.

Fix the enrollment, tagged loads, original single locations, multiplicities and the receiver's calibrated home charge, as in the [prefix test](access.py). Allow the receiver to read the signed **change** across its last link in a known order. Its home baseline is restored between queries. Count no information in delays, other links, commands, unused suffixes or the identity of the bookings.

* The production rule admits at most one sibling reservation in a four-child star. On the sharp idle swap and inverse, a given endpoint sees one change and its negative. This is at most one independent charge symbol for that endpoint. A material trial on another copy, a private label and the previous versions do not supply another such symbol on this channel. No general serial charge read is part of the catalogue renewal rule.
* **Additional policy tested here.** Let each position in the catalogue lifetime carry at most one further serial ternary response. This grants the final empty comparison and home a response too. Treat the terminal swap as an additional opportunity even if it overlaps a position or was refused. Hence $Q≤d+3$. This is a generous upper bound under this policy. It does not construct a way to use all those positions. It also applies if the query order depends only on previous responses, since then the response tree has branching at most three.
* A stricter implementation that charges one local appointment per home exchange must pay twice for each nonlocal target, once to receive it and once to restore the baseline. Even allowing one queried home and skipping the final restoration, $q$ scanned targets cost at least $2q-3$ home exchange slots. The main bound grants **both** exchanges within one response. Remote travel and intermediate custodial checks cost the home no slots in the bound.

At fixed tagged loads and enrollment, the original catalogue is the same for every tested rearrangement. Its many origins are therefore no side channel for this alphabet. A length $Q$ response transcript distinguishes at most $3^Q$ messages. Even crediting a variable length as extra information gives fewer than $3^{Q+1}$. An unrestricted number of charge changes packed inside one commit, electing a different recipient for each query or giving the receiver summaries of other readers' scans would change the policy.

## A diameter bound for every component, including isolated receivers

Use the [uniform fourfold refinement](../../../../../../model/executable_model/spherical_carrier.py). Write $n=2^{202}$, $N=20n^2$. A little triangle is an owner. The **primal** sides are the little triangle edges. The **dual** links join adjacent owners across those sides. Mark a primal side missing if its dual link failed mutual enrollment. Group missing sides by sharing a vertex, taking the transitive closure. Trees, bridges and circuits all count.

**Deterministic detour.** Suppose every such cluster has at most $K-1$ edges. Two owners anywhere on the full carrier have a dual walk of length at most

    D₀ = 20 · 3(n−1) + 19

before failures. Follow a simple path of original icosahedral faces. Within each face a generic straight segment joining interiors of the chosen little triangles crosses at most $n-1$ lines in each of the three families of interior subdivision lines. Choose the two triangles adjoining the same little side for each transition to the next original face. The argument uses a combinatorial drawing, with no inferred metric.

Now take endpoints in the **same enrolled component**. For any missing cluster crossed by the walk, replace the part from immediately before its first crossing to immediately after its last crossing. The two bounding triangles lie in one complementary region of that cluster on the sphere. Indeed they connect to the respective endpoints without crossing that cluster, and the endpoints admit an enrolled path by hypothesis.

A connected finite graph on the sphere has a single boundary walk for each complementary region, allowing repetitions. To see this, thicken a spanning tree to a disk. Each additional edge in the embedding runs across one complementary disk and splits it into two. Shrinking the thickening gives the boundary walks, with a bridge traversed twice. For a cluster of $m$ sides all the boundary walks together thus have length $2m$. Follow the chosen region from one bounding triangle to the other. At each successive cluster vertex go through the fan of little triangles between the incoming and outgoing cluster edges on that side. The fan uses at most five intervening dual steps because the primal degree is at most six. Every crossed side is enrolled. A missing side incident there would belong to the very same cluster and divide that fan. This also covers turning around a leaf.

The replacement uses at most $10m$ enrolled steps and introduces no new missing crossing. If length is $l$ with $f$ missing crossings, the quantity $l+(10(K-1)-1)f$ cannot increase. Repeat until there is no failed crossing. Therefore the maximum enrolled distance inside **any** component satisfies

    D ≤ D₀ · 10(K−1).

The [small test](lifetime.py) checks the bypass for all 4,096 failure patterns on an octahedral sphere. It enumerates 43,008 distinct triangle-pair comparisons counted across clusters and patterns. For each pair in the same complementary region it constructs a path using only enrolled sides incident to that cluster. The general implication is the boundary argument above.

**Which preparations meet the cluster bound?** Use exactly the independent side draw of [the counting argument](GEOMETRY.md). The failure probability per side is $p=31/256$. From one primal vertex expose distinct incident sides in a fixed queue order. Expose further sides only at vertices reached by a missing side. At most six trials enter the initial queue. Each discovered missing edge adds at most five fresh trials. Thus a $K$th discovery must occur by trial $6+5(K-1)=5K+1$. Independence gives the same Bernoulli probability at each fresh trial. Pad a prematurely exhausted queue with independent unused draws solely for the bound.

For $X$ the number of failures in $5K+1$ such trials, $E[2^X]=(1+p)^{5K+1}$. Markov's inequality and a union over the $N/2+2$ primal vertices give

    Pr[any cluster has ≥ K edges] ≤ (N/2+2) (1+p)^(5K+1) / 2^K.

At $K=4400$ this is below $1.81×10^{-110}$. The [arithmetic check](lifetime.py) uses rational inequalities. This claim is unconditional in the independent offer ensemble. No posterior probability for the released seed or an unseen completion of its aperture follows. The deterministic detour is valid on any actual graph meeting the stated cluster hypothesis.

## Check on existing records and consequence for a horizon

The replay recovers the enrolled graphs from the two complete [release](../../../RUNS.md) archives and checks the original receivers' round-trip work. The measured thresholds are from [the fixed inventories](access.json).

| Receiver and release | Productive comparisons | Seal version | Generous responses | Required prefix |
| --- | ---: | ---: | ---: | ---: |
| Owner 0 on Level 1 | 11 | 12 | 14 | 31 |
| Owner 0 on Level 2 | 24 | 25 | 27 | 120 |

On Level 202 [observer 0](../../../runs/level202-r7904/level202-central.json) has 91,149,110 origins through version 7,904. Neither that number nor the boundary of the 378-owner panel is a measured seal. The local 141-query threshold for the panel fits within that count of versions. Only the proposed **full-sphere** test is ruled out by the large bound under its assumptions. The inputs are the [existing receipt](readings.json) for release `20261203-electric-seams-v1` and its Level 1, 2, 202 radius 3,000 and 202 radius 7,904 manifest SHA-256 values in that order.

~~~text
af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3
1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594
4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47
c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac
~~~

For the displayed decimal $P_★=1.6309682414$ the smallest unrestricted ternary length with $r\log 3≥NP_★/4$ is $r_0≈0.371143N$. Even summing $10^{55}$ windows of the generous size $D+3$ leaves fewer than $r_0$ responses. A fixed receiver keeping all past comparisons would need more than $10^{55}$ such windows to reach the proposed threshold by this serial channel. This is an accounting bound on hypothetical additional windows on the same graph. Running the original renewal again on unchanged tagged loads would just copy the same facts.

[Continuing programs](../../../CLOCKS.md) can have a separately supplied finite record horizon. The specification gives no uniform bound on that horizon or general permission for repeated protected charge routing. Finiteness of each program alone cannot impose the one-seal limit. The observer would need a physical rule fixing its later appointments, accessible memories and admitted exchanges. An upper bound on a restricted code does not bound the entropy of *all* public messages, nor identify a physical horizon area. The one-seal result and the long-scan [conditional lower bound](GEOMETRY.md) address different access assumptions. OW-28 remains open.

From the RER root with NumPy and the project Lean environment, replay the finite checks using

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/charge_routes
python3 -B "$d/lifetime.py"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Lifetime.lean")
~~~
