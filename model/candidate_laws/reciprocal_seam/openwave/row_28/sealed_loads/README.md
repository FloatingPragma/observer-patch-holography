# What can a sealed receiver recover without another appointment?

[Conditioning on observer 0’s first 7,904 updates](frontier/README.md) gives a reach above 99.7% except on a set of probability below 10⁻¹⁰⁰ under independent preparation. One isolated memory at the proposed quarter area then misses more than 9.75% of uniform late questions on the stated classes. The comparison gives no probability for a fixed seed.

On both complete small releases, owner 0 and its first enrolled neighbour agree on **every addressed home load in their component**. The first empty update seals each journal. No later exchange, external input code or continuing clock is needed. At fixed inventory the uncertainty in these readings can exceed the proposed horizon count even when a receiver is given all the load totals.

This addresses a limitation of the [serial charge reader](../charge_routes/README.md) and extends the [fully enrolled selectable-input calculation](../fixed_capacity/README.md). It tests **one premise** of [OW-28](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L132). It gives no identification of these native records with a physical horizon and no new value of Λ.

[Design](DESIGN.md) · [Replay](loads.py) · [Receipts](receipts.json) · [Tests](test_loads.py)

## What the two receivers can check

The [native rule](../../../SPEC.md#renewal-of-an-observer-record) uses the earliest mutually enrolled sharp reading at each home. An isolated home has its preparation seal. No earlier load-changing service at that home exists. Origin and reading then travel together. Induction on renewal version gives exactly the ball in enrolled hops, since each comparison takes the union of the previous catalogues. The first empty update proves closure by shortest paths. Every receiver in a component can sort the same addressed word at its own seal. A change to a later repair cannot revise an earlier reading. Comparing the words requires neither simultaneous seals nor a calibrated travel time.

For each full small release the [engine](../../../engine.py) checks the mutually enrolled endpoint reports and recovers the original sharp readings. The distance compiler and a descending asynchronous execution of actual versioned renewal each reproduce the archived load, first arrival and supplying slot for every reachable receiver and origin, plus all missing entries. The second sphere includes a separate three-owner component inaccessible to owner 0.

| Level | Owners compared | Seal versions | Vacant, single, double at reachable homes | Receipt cells checked per schedule | log placements / whole sphere size |
| --- | --- | --- | --- | ---: | ---: |
| 1 | 0, 16 | 12, 13 | 12, 56, 12 | 6,400 | 0.766824 |
| 2 | 0, 64 | 25, 25 | 48, 221, 48 | 102,400 | 0.798157 |

For a control, interchange the remote home readings at 1 and 2 before renewal only. The two complete lists change at exactly those addresses on both spheres. The totals and both receivers' own initial readings stay fixed. Owner 0 cannot distinguish the two words through version 1 and can at version 2. This is a counterfactual input to renewal. No physical write into a sampled history is assumed. Separate tests erase an enrolled path, reject a repeated origin and enumerate all ternary lists through length seven.

## A conditional information bound at Level 202

Fix the observed enrollment graph G. On the independent preparation branch the original sharp loads at distinct addresses are independent of each other and G with probabilities (1,5,1)/7. Let W be the addressed word at the m selected sites of a component. Selection uses G alone. One may also reveal a prescribed set of entries and work with the remaining m sites, conditioning throughout on those revealed values. Given the remaining counts K=(a,b,c), every word has the same preconditioning probability 5ᵇ/7ᵐ. Hence

    M(K) = m!/(a! b! c!)
    H(W | G, K=k) = log M(k)
    H(W | G, K) = m h − H(K | G) ≥ m h − 2 log(N+1)
    h = log(7/5) + (2/7) log 5 = 0.796311640174 nats.

The middle entropy averaged over K follows by the chain rule. Two integers specify K. At any fixed counts, log M also gives the uncertainty of a uniform address list in the worst-case guessing sense. The receiver decodes W exactly. For this alphabet the [support criterion](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L99-L124) gives M disjoint outputs across completed renewal schedules and continued access to immutable seals. Reading totals alone gives one. Two receivers recover the same word, so the counts cannot be multiplied.

Use the [missing-circuit proof](../charge_routes/GEOMETRY.md#what-can-close-a-route) with N = 20·4²⁰². Except for probability at most 10⁻¹⁰⁴ + exp(−400), all receivers reaching more than 367,001 origins share a component of at least 0.93N owners. For such a graph, even after subtracting 91,149,110 prescribed entries, the mean conditional entropy above exceeds **0.74056 N**. The following stronger statement concerns the inventory actually sampled on the independent branch.

1. Put δ=10⁻⁵. The number of non-singles among m independent loads is at least (2/7−δ)m except with probability ≤ exp(−2mδ²) < exp(−400), by the [bounded-difference argument](../charge_routes/GEOMETRY.md#a-local-area-bound-in-numbers-of-addresses).
2. Each word meeting that bound has probability ≤ exp(−m(h−δ log 5)) < exp(−0.74055 N) before conditioning on K. Across at most (N+1)² inventories, classes with M ≤ exp(0.7405 N) satisfying the bound therefore have aggregate probability below exp(820−0.00005 N) < exp(−400).
3. Thus, outside a joint exceptional set smaller than 10⁻¹⁰⁰, **the sampled inventory permits more than exp(0.7405 N) distinguishable placements** in that component. The same lower bound holds for the entire list by adjoining the revealed entries. The [rational checks](loads.py) use positive terms of the logarithm series, N+1 < 2⁴¹⁰ and e > 2.7.

The [certified Level 202 summary](../../../runs/level202-r7904/level202-central.json) counts 91,149,110 origins by observer 0's version 7,904. This is a prefix, with no seal. That size motivates the allowance above. At a fixed graph already satisfying the size premise, the unseen-load calculation survives conditioning on any values in one such graph-selected prefix. The small joint failure probability is for the independent ensemble before selection. It is **not** a posterior likelihood for the unseen archive. No full Level 202 closure was simulated.

## What would falsify an identification?

For a good inventory class, a memory with at most exp(N P★/4) distinguishable records, P★ = 1.6309682414, recovers a uniform list with probability **below exp(−0.33275 N)** if the decoder has only that memory and the stated side information. Each memory output can successfully name at most one list for a deterministic decoder, and randomizing cannot improve the optimum. Thus a claim that this memory preserves every such native word under these assumptions fails already at the completed catalogue. A shorter lifetime after sealing cannot fix the mismatch. A stop before sealing, missing origins, or restrictions on the retained comparisons can change the problem.

There are three different questions. Renewal distinguishes M possible sampled words at fixed counts. A sender with one frozen preparation and only a choice of renewal schedule sends **one** possible word. A known fixed release seed also leaves zero uncertainty about the deterministic catalogue. An uncertain finite seed supplies at most its own entropy. As a control, copying one common random load everywhere preserves each one-site probability yet leaves one placement at every supported inventory. Independent draws, unlimited retention through the seal and the eligible physical receiver therefore matter. No result here establishes that a horizon permits those inputs, that every authorized physical continuation preserves the catalogue, or that late observers must reconstruct it. **OW-28 remains Open.**

## Reproduction

From the research repository the first two commands use tracked files. The third checks the mounted small archives and all three named run manifests. It uses the tracked Level 202 summary only.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sealed_loads
python3 -B -m "$m.loads"
python3 -B -m unittest "$m.test_loads"
python3 -B -m "$m.loads" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~

Release 20261203-electric-seams-v1. Both small seeds are 2026120113. Manifest SHA-256 for Level 1 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, for Level 2 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`, and for Level 202 radius 7,904 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
