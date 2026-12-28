# Can receiver 160 identify the full route among its contiguous suffixes?

**Two settings identify launch at 1940 within this 17-preparation roster.** Reprepare the same angular guide for each trial. Release one unit from 1940, from any of the other 15 stations on its 16-link flight path, or directly into 160. After capture or deposit, fund only 160 and allow ordinary service. Both settings reach their registered credits for every origin. The only data needed are 160's own paid events. [Guide and original captures](README.md) · [Native replay and bilateral check](roster.py)

First check that 160's first local paid event is the capture from 417. The direct-deposit control instead issues first when funded. Apply the following two tests, each including that initial check.

| Batch at 160 | Positive event in 160's book | Origins giving that event |
|---|---|---|
| 12 grants, event A | Credit 2 from 1601 **and** credit 28 from 417 | 2035, 2038 |
| 13 grants, event B | Credit 29 from 167 | 1940, 2035, 2038 |

Thus a repeatable unknown origin gives B and fails A exactly when it is 1940. The negative classification at either setting uses a paid event with a different outcome. A smaller batch of seven distinguishes the particular two-link substitute at 320 on credit 4 alone: 160 receives from 1601 after the far flight and from 417 after the two-link flight.

**An unresolved source mixture can be measured.** The two event sets are nested and differ by exactly one origin. If the same mixture is independently presented to each setting, its far-source fraction is exactly **Pr(B | 13 grants) − Pr(A | 12 grants)**. Absolute errors on the two event frequencies add. Equivalently, choose the settings with equal probability. Each alternative fails exactly one far-source prediction, so twice the rate of disagreement gives the total alternative fraction. A single successful event cannot identify an individual origin in a varying mixture. Correlation between the source and the selected setting invalidates the common-mixture inference.

**Why two settings?** In the tested range of one batch of 0–13 grants, every budget other than 12 gives identical complete local books for 1940 and 2035. At 12 grants, the complete 1940 book differs from every alternative, but its 71 words are a strict prefix of 2037's. That alternative adds six words including three receipts. A separate end-of-run announcement could distinguish those two terminal books. The two-setting protocol uses positive, locally reached credits in both cases. The result is bounded to these batch sizes, not all possible inquiry programmes.

Run `python3 -IB roster.py` here. It reconstructs all suffixes from the archived 16 paid links, checks every transfer against its receiving book or its true physical drain, and repeats with radius 49 and forward traversal, then radius 61 and reverse traversal. The source inference assumes the registered parked exterior, initial ready sides and one release on this guide. It measures the route history's response to a new outgoing inquiry. It supplies no particle species or incident optical frequency.
