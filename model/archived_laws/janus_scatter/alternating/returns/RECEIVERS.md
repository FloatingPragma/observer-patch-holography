# Twenty listeners suffice and each is needed

**Janus Scatter · Agreement · 2a and 2b.** On the 80-home chart the turns heard by homes $3,7,11,\ldots,79$ determine both vacancy slots on receipts 2 through 10. This requires comparing reports after collection. Twenty is minimal among fixed sets of listeners restricted to turns received directly from corner authors. The final law remains open.

[Plan](RECEIVERS_PLAN.md) · [Reader](receivers.py) · [Counts](receivers.json) · [Checks](test_receivers.py)

## 2a · What the receivers get

Use the [contact circuits](../echo/BLIND.md). Each of the 20 homes on no five-cycle has three neighbours lying on five-cycles. Together their neighbours cover all 60 such homes once. We call the listeners centres and their neighbours corners. Keep the identity of each author and the turn in each message it sends to a centre. Exclude the centre's own turns, all individual contact signs, directions, tags and opening copies. A turn published at entry $u$ arrives at its neighbour on receipt $u+1$.

## 2b · Recovering two slots

Use the [31,920 possible histories](CORRECTION.md) allowing either rotation at every meeting, even if inconsistent with earlier tags. For each history compute the departing turns, retaining only corner authors. Sort these lists of reports. For any two different answers the longest common prefix must occur at some adjacent boundary between answers, since all lists sharing a prefix are consecutive. Take one more publication than that longest tie. Check directly that each prefix of this length admits only one pair.

| Receipt whose vacant slots are sought | Last corner publication needed | Delivery to listeners |
| --- | ---: | ---: |
| 2 through 5 | 5 | 6 |
| 6 and 7 | 7 | 8 |
| 8 and 9 | 9 | 10 |
| 10 | 11 | 12 |

These prefix lengths are sharp for the enlarged catalogue. With the full 80-author readout some positions are [identified earlier](CORRECTION.md). The smaller reader recovered every one of 8,640 held-out pairs on 240 repeated and 720 fresh releases. The comparison supplies the author correspondence and alignment by local entry. It establishes a reconstruction of occupied slots in this preparation. It gives no identity through collisions, physical position or clock calibration.

## Why losing one bit matters

Start with vacant slots 0 and 21. They first meet at home 12 on receipt 9 in slots 36 and 38. The surviving tag at 37 came from slot 41 on receipt 1 by eight transfers. Its sign is unchanged. The two possible signs give different pairs on receipt 10.

| Sign received at 41 | Vacancy addresses on receipt 10 | Authors departing from quiet on publication 11 |
| --- | --- | --- |
| Negative | 12 and 47 | 4, 8, 12, 16 |
| Positive | 47 and 50 | 0, 4, 8, 12, 16, 19 |

Every earlier published turn agrees. Home 19 is a centre. Thus the sole distinction in the admitted reports is the last turn from corner 0 to centre 3. Reversing this inference, the sign that home 13 receives on its third contact predicts a reading eleven deliveries later at home 3.

The [chart rotations](../../order.py) preserve cyclic order and send 0 to every corner. The same test with twelve seeds at each rotation gave 382 positive signs and 338 negative ones. Both outcomes occurred at every rotation. In each case erasing that last corner turn left identical admitted inputs with different held-out pairs.

Hence each corner must contribute its last bit to a reader that is always right on these preparations. One listener can hear at most three corner authors directly, so at least twenty are necessary. The bound does not cover readers using centre authors, individual signs, adaptive choices of receiver or other records.

## Replay

Set up the [Collider kernel](../../README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.returns.receivers "$KERNEL"
~~~

The [counts](receivers.json) give the digest of the repeated books, matching the [clock experiment](correction.json), the digest of the fresh books and positive counts in rotation order. Both sets were settled independently in Python and compared byte for byte with the Collider.
