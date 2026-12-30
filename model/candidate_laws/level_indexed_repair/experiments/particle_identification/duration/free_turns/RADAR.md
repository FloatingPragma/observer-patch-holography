# A reply comes back one return later at fixed endpoints

**The first echo took three returns in 90 preparations and four in six.** In those six, the last payment on each of two routes failed at the same intake. Moving just one shortage earlier restored the count of three. Reversing the order in which the observer accepted the payments changed which route appeared first whenever both brought the news. It never changed the count.

These are readings on whole Levels 2, 3 and 4 of level-indexed repair v0.1. The final law remains open. The [plan](RADAR_PLAN.md) specifies the opening, the observers and the calls. The [follow-up](SEAL.md) tests whether the remote station can recognise a delay even with all payments at both endpoints intact.

## 2a · Two books and a held prediction

Write t for twice four to the level. The two reporters are 0 and W = 2t+3. Their books contain the newest mark they have heard from each other at each receipt. A mark counts incoming payments at its author. An intake is a group of receipts between two bursts of issues. Each intake at 0 includes one payment from V = t+1. Count the V payments between the ends of two intakes, excluding the first intake and including the last.

Take Level 2. Observer 0 starts after its first intake, at credit 3. Observer 67 has heard that news by the end of its third intake, credit 9. On an ordinary return, 0 knows mark 9 by its fourth intake. With simultaneous losses at that intake, its sequence of end marks is **0, 3, 6, 6, 12, 15**. The first mark from 67 known to cover the start is now 12. Count even the intake with just V's payment. The echo took four returns.

Use only 0's receipts and the declared priority to forecast W's first six end marks. The first two are zero. The other four equal 0's cumulative credits through its first four intakes respectively. The first payment bringing each increase at W is from 4 in increasing order and 2t+6 in decreasing order. All 96 predictions held. In the reverse direction, compare the two priorities at 0 on intakes two through six. Of the 240 comparisons, **177** changed first payer, **54** kept the only available fast route and **nine** had no new mark. Thus the first payer alone cannot fix a bearing independently of this receiver setting.

## 2b · Start again one intake later

For each start find the first end mark m from W for which W's book at credit m has already heard at least that start credit. This is the [two-book comparison](EXCHANGE.md). It requires no simultaneous start.

| Both routes miss together | Preparations | First start | Second start |
| --- | ---: | ---: | ---: |
| On intake four | 6 | 4 | 3 |
| On intake five | 6 | 3 | 4 |
| All other settings | 84 | 3 | 3 |

The alternating count at 0 through the six intakes was 0, 1, 1, 1, 2, 2. Only a joint loss on intake five changed it, postponing the second exchange to intake six. The count alone misses the first delay. On inspecting the same books from W, starting at its intake j for j from two through four, we found three returns except for a joint loss at 0 on intake j+1. That gave four. This reverse comparison is a follow-up.

### When do the references have equal periods?

Use the [local response assumption](PAYER.md) only on repeated complete passages. Measure from a particular incoming payment to the receipt of a particular outgoing payment in the immediate reply. Assume a positive delay repeats for the same payer, responder, ordered intake, outgoing contact, burst width and slot. Allow separate delays at different stations. This ignores older history, masks and marks.

V and 3t pay one another on every turn, as do W and 2t+24. All four keep the same complete intakes and replies. The sum of the two delays around each loop gives a fixed period. Call them R and S. The dates of the V payments at 0 therefore differ by R per turn, those of W's payments at 4 by S.

Choose intakes i and j at 0 between two and six with the same full passages through 7 and 0. The reader finds such a pair in every case. The payment from W reaches 4 at intake i−1. The next two payments reach 7 and then 0 at intake i. Repeating this path for j gives a gap of (j−i)S between the two arrivals from 7. At 0 use the same outgoing reply to V for the arrivals from 7 and from V. Subtracting the repeated delays to that reply makes their two gaps equal. Hence (j−i)S = (j−i)R. This fits the local order, for example by placing each ordered intake and reply in successive disjoint groups with fixed positions within a group.

This calibration skips every shortened passage on that path. It gives a common period **within each preparation** under the stated assumption. A dependence on the history even at full passages could invalidate it. The counts include waiting. They do not measure free propagation speed or determine proper time.

## 1 · What failed along the way

The [reader](radar_read.py) traces both shortages from the signed issues and receipts. On Level 3 it found a further missing payment at 524 from 275 on intake six, even in the fully funded control. We [replayed](radar.py) all 32 cases adding the books of 275 and 284. Their complete run digests match the originals. Station 275 borders a collector. It pays the collector and 524 on its fifth reply, skipping 284. Station 284 then omits 275, whose sixth reply pays only 284. That omission reaches 524 after the tested launches. We retain it in the checks.

### The early marks on a complete Level 202 sphere

On the Level 4 opening the [address check](dose_extent.py) compares 757 registers within fourteen contacts of the 27 watched sites. It keeps each coarse face and local index while changing the face stride from 512 to twice four to the power 202. The sides, rank order and absence of collectors throughout the required neighbourhood agree. Use the same specified balances and lost sides there. Unspecified full bursts pay every side, regardless of starting direction.

The turn from even to odd and back bounds causal reach. An even site pays before its first intake. An odd site first receives and then pays. Each transfer can carry a new mark across at most one contact per such half turn. The only paths of length three from 0 to W go through 7 and 4 or through 2t+1 and 2t+6. All other simple paths need at least five steps. Thus 0's mark at intake i first reaches W on intake i+2. W's mark at intake j can reach 0 at intake j+1 unless both final payments fail then. V cannot bring that mark yet. The lost payments follow the programmed sides, one step per transfer, until 0 absorbs them with its two spare units. Through six intakes at 0 and W and the seventh payment from 0 to V, all these dependencies lie inside the checked neighbourhood. This finite implication concerns the early reports and the two starts at 0. It is not a full Level 202 replay.

Run `python radar_read.py` for the recorded checks. With the law environment, `python radar.py` and `python radar.py --collector` repeat the settlements and compare both enumerations. The [manifest](../../../../openwave/MANIFEST.sha256) identifies both archives.
