# Can one home identify the remote preparation?

**Janus Scatter · 2a · Observer measurements.** Home 0 can locate one selected remote sign among 238 alternatives using the order of its own arrivals. The reader sees no remote address in the comparison. It needs the contact chart and a known family of preparations. The final law remains open.

[Plan](SOURCE_PLAN.md) · [Reader](source.py) · [Measurements](source.json) · [Exact comparison](test_source.py) · [Two returns](ORDER.md)

## A tie that the combined experiment breaks

Use the positive comparison hand on 80 homes. Prepare either no external negative sign or a single negative second sign on any of the three opening contacts of the other 79 homes. This makes $1+3\cdot79=238$ possibilities. Number a directed contact by three times the home address plus the slot in cyclic order, starting at zero. Our target is 31, the sign sent from home 10 on contact 1. We chose it because its predicted path can reverse the order of two returns.

For each preparation home 0 can launch a probe on slot 0, a reference on slot 1, both or neither. Use only the negative arrivals addressed to home 0 in the twelve receipts. [Decode each sign](CAPACITY.md) from three pulse signs in the neighbour’s word. Hide the envelope, forwardings, local route and other results from the comparison. The table shows the two candidates that survive all three separate tests. Each entry gives the receipt followed by the contact.

| Launch | 10 on slot 1 | 19 on slot 2 |
| --- | --- | --- |
| Neither | None | None |
| Probe | (11, 2) | (11, 2) |
| Reference | (6, 0), (12, 0) | (6, 0), (12, 0) |
| Both | (6, 0), (11, 2), (12, 0) | (11, 2), (12, 0) |

With no local launch, 224 preparations give the target record. A probe reduces this to two. The reference launched separately still leaves those two tied. The joint launch alone selects only 31. The fixed positive rotation leaves all 224 tied even with all four tests. Each opening then follows a path independent of the other occupied contacts.

The joint launch has a useful limit. Even with all receipt indices, only 20 preparations have unique readings in that experiment. Another 214 share one record and four fall into two pairs. All four experiments together isolate 22. This selects particular preparations in a small family. It gives no general inverse for a sphere.

## Remove the counts

As a further check after selecting the example, keep only the ordered groups of contacts carrying negative signs. Allow a separate increasing change of clock readings on each release. Preserve simultaneous arrivals as a group. The two candidate joint records become $(0),(2),(0)$ and $(2),(0)$. The reader must know when the book is complete.

The joint experiment still isolates 31 among all 238 cases. The probe alone leaves four candidates under this coarser comparison. Across all four experiments, 21 cases remain unique and 209 still give a single common reading. Knowing that the joint sequence alone distinguishes this case does not determine the duration between any two arrivals.

## What was measured

The [series](source.json) contains two digests, each over 952 whole books in preparation order, including all neighbour receipts. The entries under classes give the size of a class followed by the number of such classes. The panels use receipt indices. The ordinal comparisons use the contact groups alone. The reader groups identical records before looking up the target. Each full book was compared to the independent Python service. The [path check](test_source.py) also computes the classes from the local rotation acting on the set of occupied contacts. Those paths predict the sign readings only. They cannot replace the settlement or reproduce the rest of the pages.

This experiment relies on controlling the background. Reversing an undisclosed independent fair opening sign on a random background leaves the distribution of openings unchanged. Every subsequent test on those books then has the same distribution. The result here does not locate a disturbance in such an ensemble. It identifies a directed opening in a fixed chart. A spatial distance or a source of gravity requires independent measurements.

Run from the repository root with the [pinned kernel](README.md#replay).

~~~sh
python -m model.candidate_laws.janus_scatter.source "$KERNEL"
python -m pytest -q model/candidate_laws/janus_scatter/test_source.py
~~~
