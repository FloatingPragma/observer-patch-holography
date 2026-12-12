# Can an actual birth change a nearby clock comparison?

Yes. A birth can make an otherwise granted clock reading unavailable. A different intervention changes the reciprocal signal gain and the first arrivals at the receiver, even with the birth and the clock reading fixed.

The [C++ experiment](custody.cpp) runs the [native kernel](../../../coupled/coupled_run.cpp) on the complete Level 1 sphere. The unmodified run reproduces all 3,840 archived material bytes. Every comparison holds all 80 initial loads, physical mouths and detector random streams fixed. All sibling proposal winners also agree. The two changes to the sealed preparation are independently selectable. The first lowers observer 11's ballot to one less than 13's. The second withdraws 10's offer to 11. Both are counterfactual preparations on the archived wiring. The [receipt](custody.json) gives the release, seed, table and archive digests. [Independent comparison](custody.py) · [Finite connectivity proof](Custody.lean)

## The four comparisons

Owner 10 starts double. Observers 11 and 13 both start vacant. The first eligible contact with 10 forms a pair. Observer 9 wins the sibling proposal to 11 in every arm. If 11 formed with 10, custody bars 9 from using 11. Otherwise 9 reads its two local hand settings, and 11 records the transfer receipt. The hand settings are exposures in units of \(\pi/6\). A refusal supplies no duration.

A separate matched probe on seams 9–37 and 36–39 reads the first field-step response per electric third. Interchanging sender and receiver gives the same gain. For the source column, instead take the difference between the two actual birth words at 10 and read it on 36–39 after one field step. The two other strict pairs have matched words.

| Preparation | Partner of 10 | Hand at 9 | Origin counts at 11 for 10 and 13 | Reciprocal gain | Source contrast |
|---|---:|---|---|---:|---:|
| Archived | 11 | Refused | 1, 2 | 1/9 | 1/3 |
| Lower ballot | 13 | 50, 86 | 1, 2 | 1/9 | 0 |
| Withdraw offer | 13 | 50, 86 | 5, 6 | 2/105 | 2/35 |
| Both | 13 | 50, 86 | 5, 6 | 2/105 | 2/35 |

Keeping the offer and changing the ballot moves the birth and changes clock access. The known probe keeps its gain. With the lower ballot already selected, withdrawing the offer preserves the birth and both hand readings. It joins two faces of areas 1 and 29/6. In the declared chart the gain becomes \(h^2/(35/6)=2/105\). The area of the whole chart stays 40. The same three births also occur with the original and changed ballots when the offer is withdrawn, controlling for a direct ballot effect on the hand. In every active case the native hand uses chart 38, trial 97 and records phase bits 4.

This separates the change in the signal written by the source, the availability of a terminal comparison and the geometric response to an independent signal. Conditioning on a birth alone can mix them. On this construction the enrollment choices precede repair. A measured change of signal caused by moving a birth between seams does not establish that the birth changed the area.

## How far can the released material operations take a clock?

Consider the graph of all strict primary and accepted terminal stock transfers in one batch. Strict partners form a matching. Accepted terminal transfers also form a matching because every sibling proposal occupies its star's single reservation. A receiver with a strict partner can take a transfer only from that partner. Of two strict partners, only the lower address can initiate a transfer. Thus every vertex has degree at most two. A path of three bonds without backtracking would have to alternate between the two matchings.

* Strict, terminal, strict violates custody at the receiver.
* Terminal, strict, terminal requires both central partners to have smaller addresses than each other.

[Lean](Custody.lean) checks the degree and no-third-step conclusions under exactly these four properties. A connected group therefore has at most three owners. All four native runs attain three. This bound applies to transfer of the original stock in the one registered batch. It leaves the journal, propagating field, influence on later service decisions and repeated commissioned releases separate.

## Could a single changed ballot affect a distant birth anyway?

Yes on a suitably prepared path. Here is a bound conditional on fixed loads and enrollment with independent continuous ballot priorities, even for a deliberately dense alternating array of extreme loads. It concerns that ensemble only. The actual deterministic seed needs its own replay.

Strict flags are the [greedy matching of initially opposite extremes](../free_probe/sharp_response.md). If just one ballot changes, the relative order of all edges away from that owner stays fixed. Any changed matched edge away from the owner was blocked in the other arm by an earlier matched edge at one of its ends. The blocker also changed, since it shares an endpoint. Continue toward earlier edges until reaching an edge incident on the changed ballot. This yields a chain with strictly descending priorities away from the source after the first edge. No changed vertex has more than two changed incident edges, since the two arms each give a matching. A revisit cannot occur before reaching the source, as it would require a third changed edge or an immediate reversal. Thus a changed partner at enrolled distance at least \(r\) requires a simple prefix of length \(r\).

For adjacent contacts \((a,b),(b,c)\), the lexicographic order on larger then smaller ballot ranks places the first ahead exactly when the ballot at \(a\) exceeds that at \(c\). [Finite comparison](Custody.lean) Hence both alternating subsequences of the \(r\) off-source ballots must decrease. Their probabilities multiply on a fixed path. A trivalent graph has at most \(3\cdot2^{r-1}\) such paths. Consequently
\[
 \Pr(\text{changed partnership reaches distance }r\text{ or farther})
 \le \min\left(1,\frac{3\cdot 2^{r-1}}{\lfloor r/2\rfloor!\,\lceil r/2\rceil!}\right).
\]
For example the bound is \(8/675\) at 12 transfers and \(8/66976875\) at 20. No iid assumption on the loads is needed. Conditioning on already selected long chains would change the ballot ensemble. This screen concerns a specific route to a remote material response. It leaves a physical bulk map from clocks and ranges open.

From the RER root with a C++17 compiler run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.custody --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_26/free_attraction/Custody.lean)
~~~
