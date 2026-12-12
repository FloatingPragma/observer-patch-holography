# Reading both moving ends

## A finite statement for any order

Use the same sharp preparations away from one launch, the same consents and ballots and the completed [primary repair](../../../SPEC.md#material-repair-and-booked-measurements). Compare arm 0 with an empty launch to arm 1 with a double there. Never infer elapsed time from ranks. A prefix includes all previous services of either participant. Services on disjoint contacts commute. A new enrolment pattern depending on the answer would require a different argument.

The first output of the repair on loads x,y equals x unless the two are opposite extremes, when both become one. This map is nondecreasing in both arguments and preserves the pair total. Thus the load differences stay nonnegative and always sum to two. Each unaffected contact is the same in both arms.

* Until the first comparison with a common extreme both units remain together. At such a contact just one arm gives a new pair. The difference is now one at each end.
* A difference of at most one at a site cannot grow past one. An output of two or zero requires that same input. Hence the two units can never reunite in the primary process.
* An encounter of the two ends is quiet on both copies since the smaller loads are in {0,1} and the larger in {1,2}. A differing strict event moves one unit to an unchanged extreme, leaving a single in both arms behind. A single can never be an extreme later. Thus the newly reached vertex has never been part of this path.
* At its previous birth the old end became single in one arm. Only the other arm can now have a strict event there. The changed strict contacts therefore form a simple path whose edge labels alternate between the two arms. Every service with just one strict event adds a link. All other services preserve the path.

[Lean](Pair.lean) verifies the local inequalities and gap transfer. Induction gives the prefix statement above. [Tests](test_ends.py) exercise every prefix of 720 orders and all 27 exterior preparations on four sites. The result concerns the material law even if the strict outcome has an unread collar or the electric reads are delayed. The proof uses no booked return, mobile background assumption or free velocity.

## From the path to the charge, and back

An initial extreme is neutral or carries −e, and a newly formed single has mean −e/2. The two assignments of a [strict pair](../../../electric.py) each have two collar terms of squared amplitude 1/4. Different births involve disjoint stocks with independent sharp outcomes on these preparations. The free field acts within the sharp sectors and preserves their probabilities. An initial single never moves, so its contribution cancels in the mean difference. At every prefix the mean charge difference at a holder equals −e/2 times its load difference. After the first split, both end means equal −e/2 exactly.

On each arm two distinct final readings have covariance −e²/4 on a birth and zero otherwise. Their covariance difference sees exactly the changing path and the sign identifies the arm. [The reader](read.py) gets the sums, joint products and counts for every compared contact in each preparation. No source, service order or earlier load data enter recovery. In the held example the full excess at one owner and zero changed covariances recover a single location. In the moving examples only the two ends have a nonzero mean difference. Traversal from the smaller offset fixes the reporting order. Shuffling to the product of marginals preserves the means and destroys all the link tests.

A finite detector with ideal sharp resolution can require both outcomes at each end and a sum of −e every time. A true link is missed with probability 2^(1−m) in m independent copies. Two independent, varying weak signs give a false link with probability at most 2^(−m). A constant cannot pass. For the 74 contacts in the short example, 15 copies per arm suffice to bound any link error by 296/32768, under 1%. This is a prospective bound. The deposited panels are complete simulated distributions.

The two sender choices both give a vacant first arm at 969 and 974. In the second arm either orientation produces exactly the same two charge outcomes at their shared contact, including the same keyed orientation of the two outgoing weak charges. All prior differing comparisons are quiet and all subsequent material inputs agree. Thus the entire terminal charge law is identical. The signed incoming contrast at that contact distinguishes the senders with certainty. Its current alone is ambiguous on zero. One sign at the first endpoint together with the current also recovers its input by charge conservation. This argument leaves the link fields distinguishable.

## The optimal spatial average

Isolate the recovered path and take the double arm minus the vacant arm. The signed sum over the whole path is −e on every comparison. Every prefix ending at a single crossed path edge has a deterministic integer term and one independent fair charge, because all interior pairs sum to −e. Its mean is −e/2. Therefore it is exactly 0 or −e, equiprobably. Distinct prefixes use distinct strict edges, so they are independent even though their sets of owners overlap. This applies to independent copies of the two preparations. There is no assumption about synchronizing their random draws.

Give the first end weight one and the other zero. The weighted charge is a sum of prefix charges times the successive drops d of these weights. The drops sum to one. Four times the variance in e units is Σd². For n links,

    n² Σd² − n = Σ(nd − 1)² ≥ 0.

Thus the unique optimum decreases linearly. Across the first j links the optimum supported there has charge −ke/j with probability binomial(j,k)/2^j. At j = 8 the charge equals −e/2 with probability 70/256. Every sharp subset sum on this path is still integral. Unrelated colour spectators may have fractional charge. No inference about their quantization is made.

A Gauss-calibrated closed sum on an independent balanced preparation gives the same local charge. By [cut cancellation](../../row_01/seam_field/README.md) the addition of any divergence-free wave cannot generate the different sharp loads or these closed-sum changes with all charges held fixed. Here the archive reports changes and local charges. This implication does not require an absolute electric field over the large cut. The local-birth relay already accounts for the signal, including the two indistinguishable alternatives. Identifying a freely transported stock requires an additional comparison such as a [held reference](../material_flight/README.md).
