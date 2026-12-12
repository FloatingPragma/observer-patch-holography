# Can a late reader answer one unannounced question?

[One binary question per address](../sealed_loads/frontier/binary/README.md) suffices to test perfect recall on the independent completion. The choice of question matters on the smaller archived classes.

[Conditioning on observer 0’s first 7,904 updates](../sealed_loads/frontier/README.md) gives a reach above 99.7% except on a set of probability below 10⁻¹⁰⁰ under independent preparation. One isolated memory at the proposed quarter area then misses more than 9.75% of uniform late questions on the stated classes. The comparison gives no probability for a fixed seed.

A [clock test](../record_ball/recovery/vacuum/origins/README.md) uses these first receipts to bound any fixed contribution from each inlet and load.

At observer 0's second update, two reports arrive through inlet 0. Offset 1597150785 reports a double and 1597151107 a single. Interchanging the answers preserves every arrival time, inlet and count of loads per time and inlet. An observer retaining the addressed reports can tell them apart.

There is a conditional, quantitative test of one horizon interpretation. **Even if all arrival times, inlets and their load histograms are public, a memory of the proposed size must miss more than 8.76% of random load questions** under the full-sphere assumptions below. The question can be chosen after storage. The receiver never needs to produce a list of the entire past. This bound puts a condition on a proposed late memory. The archived prefix shows no such loss.

[Design](DESIGN.md) · [Two reports](addresses.json) · [Counts by time, inlet and load](arrival.npz) · [Results](recall.json) · [Reader](read.py) · [Level 202 catalogue](https://ldc.floatingpragma.ai/catalogue.html?board=l202#arrival)

[From memory limits to two spectral drifts](DRIFTS.md) · [Production in four clock windows](WINDOWS.md) · [Static proof without a drift measurement](../static_cap/README.md)

## What was measured

Use release 20261203-electric-seams-v1, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [collector](collect.py) authenticates the journal, checks the ranges and sums the readings back to the [independent inlet census](../../../particles/observer_census/information/README.md). Observer 0 is at offset 1597151118. Its own initial double at version zero is excluded. A query asks for a named origin's original home load in this receiver's record. It asks nothing about settlement or the origin's present position. No answer is invented for an absent origin. Through version 7,904 the receiver has 91,149,109 remote reports.

On each receiving inlet, predict the most frequent load through version 3,000. On all three inlets this is a single. The prediction gets **55,743,325 of 78,035,394 later reports right (71.4334%)**. Even an observer allowed a different best guess for every later version and inlet after seeing their totals gets exactly that score. All 14,712 later classes contain several loads. This compares decoders restricted to class information. One fully preserved addressed report always gives the recorded symbol. No assumption about an independently calibrated physical duration enters these counts.

Across all versions, 23,696 of the 23,712 remote version and inlet classes are mixed. For a class of n with largest count a, at most min(n,2(n−a)) addresses can change under permutations. If a exceeds half, at least 2a−n occurrences of the largest class must overlap. Grouping equal letters and cyclically shifting the positions by a attains the bound. If a is at most half, each block misses itself. Thus another assignment can differ at **52,075,532** addresses without changing a single class total. These are possible input permutations for the [renewal map](../../../SPEC.md#renewal-of-an-observer-record) at fixed enrollment. Other data such as the full signed material history need not be preserved. The descriptive log count is 0.794037 nats per remote address by summing log multinomials. It is neither a whole-screen density nor evidence of a random generating law.

## Conditional full-sphere prediction

Here is the exact premise that can fail. On the fixed Level 202 branch let N = 20 × 4²⁰². Suppose a late reader has access to information about the unannounced loads **only** through a retained carrier of dimension D with log D ≤ N P★/4, P★ = 1.6309682414, and the free information specified below. The bound also applies directly if the total mutual information of the memory about the loads, conditional on the free information, is at most that many nats in each tested class. Every correlated label, prior cache and ancillary share, including any entangled side register, must be accounted for. A bound on selectable zero-error messages alone does not imply this premise.

1. Fix enrollment. Use the [large component bound](../charge_routes/GEOMETRY.md) and [lifetime bound](../charge_routes/LIFETIME.md) on independent offers. Except on their stated exceptional sets, a reader reaching over 367,001 origins belongs to a component with at least 0.93 N owners. Its farthest enrolled distance L is below 1.7 × 10⁶⁷. For this receiver the address, version and supplying inlet of every arrival are determined by the graph and slot rule.
2. Reveal those data and even a graph-selected prefix of at most 91,149,110 original loads, plus the home, for free. Take the m remaining addresses. Reveal their histogram of loads for every version and inlet. There are at most (N+1)^(6L+2) distinct tables since two counts determine the third within each group. This can be a great deal of side information. Its logarithm is below 410(6L+2), small on the scale of m.
3. Use the independent (1,5,1)/7 load law from the [sealed-load proof](../sealed_loads/README.md), conditioned on this graph and revealed prefix. Put δ = 10⁻⁵. Except with probability below exp(−400) the non-single fraction is at least 2/7 − δ. Each such word has probability at most exp(−m r) before revealing the table, where r = log(7/5) + (2/7 − δ) log 5 > 0.796295. Every word giving the same table has the same probability. Summed over the tables with at most exp(0.79628 m) assignments, the total probability of such words is at most exp(410(6L+2) − (r−0.79628)m) < exp(−400). Thus for a typical table the conditional word W is uniform on M possibilities with log M > 0.79628 m. The [rational checks](read.py) use the upper bound for L, the lower bound for m and positive series enclosures for the logarithms. The joint exceptional probability including the graph is below 10⁻¹⁰⁰ on the independent branch. This gives no posterior probability for the released seed.
4. In one such class, draw one index uniformly after the late reader has retained its memory Q. For each possible question i let Yᵢ be the answer and eᵢ its error probability averaged over the word and measurement. Let e be their mean. The finite entropy argument for a [quantum random access code](https://arxiv.org/abs/quant-ph/9904093) applies with dependent ternary letters as follows, using natural logs.

       log M − log D ≤ H(W | Q) ≤ Σᵢ H(Wᵢ | Q)
                     ≤ Σᵢ H(Wᵢ | Yᵢ) ≤ m [h(e) + e log 2].

   The first inequality follows because information about a classical word in Q is at most its log dimension. The chain rule and strong subadditivity give the second. Processing Q into an answer for i cannot increase its information about Wᵢ. These measurements need not coexist. To specify the letter given the answer, specify the error indicator and, only on an error, which of two other letters occurred. Concavity of binary entropy h gives the last inequality. The same argument works for classical records.
5. The lower bound per unrevealed question exceeds 0.35784 nats. At e = 0.0876 the right side per question is below 0.357670 and the function increases up to e = 2/3. The gap exceeds 0.00017 nats using unrounded inputs. Hence **e > 0.0876**. This is a bound on the mean over a uniform unannounced address and the specified preparation class. It places no error floor on an individual word, question or known fixed seed.

## What would decide the test

Let a reference observer retain authenticated source readings outside the decoder. Prepare the independent trials, fix what the late observer may retain and exclude a return trip to the sources. After retention, present one address and compare the answer against the reference, with no hint in timing or question choice. Accuracy established above 91.24% on this distribution would contradict the conjunction of the specified capacity, isolation and source assumptions. A single correct answer would decide nothing. A larger memory that retains the whole addressed record passes with perfect recall. A decoder seeing a known seed faces a different task. One that knows only class totals can be checked directly on the archived prefix.

No observation here shows that a late physical observer inherits all those original records, that the whole carrier fits one horizon, or that the horizon bound is on total retained information. The [conditional vacuum prediction](../fixed_capacity/README.md) still requires the same calibrated horizon. The confusion between a shorter visible prefix and a physical limit of reception would change that inference. OW-28 stays Open.

## Reproduce

From the research repository root with its Python environment, the first two commands use tracked inputs only. The third streams the mounted journal and compares every count and witness, without writing.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.late_query
python3 -B -m "$m.read" | diff - model/candidate_laws/reciprocal_seam/openwave/row_28/late_query/recall.json
python3 -B -m unittest "$m.test_query"
python3 -B -m "$m.collect" "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~
