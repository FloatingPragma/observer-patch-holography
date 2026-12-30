# Dating a mark halfway between two echoes

When C recorded its 150th motor receipt, E could already have recorded anywhere from **9 to 304 marks** in the original two-echo experiment with occupied C. The earlier result tightly bounded the count between C's two replies, but left the middle comparatively free. With **21 actual echoes**, the same middle reading allows **144 to 154 E marks**. On vacant C the range narrows from **9–310** to **144–160**. These are inclusive counts from the two observers' signed books. Neither clock needs to run uniformly.

| Reading | Two echoes | 21 echoes | Motors running, no requests |
|---|---:|---:|---:|
| Possible E count at C mark 150, occupied C | 9–304 | 144–154 | 0–313 |
| Possible E count at C mark 150, vacant or sham | 9–310 | 144–160 | 0–313 |
| Largest upper-minus-lower count across C marks 4–303, either preparation | 301 | 16 | 313 |

At every one of those 300 C marks, the E count falls at most 9 below or 14 above the C count in the periodically probed books. The finite interval for any one mark has width at most 16, or at most 17 possible integers. Each of the 313 individual results, including the beginning and end of each acquisition, appears in the [count table](gaps.tsv).

**What crossed between the stations.** E requested the echo after its marks *s* = 3, 18, …, 303 and supplied the second coupon six marks later. On occupied C, its native reply issue could follow either *s* or *s* + 1 E marks. On vacant C it could follow either *s* + 6 or *s* + 7. Both the early and late occupied preparations agree; an idle grant at the sham gives the vacant result. Each reply and both incoming coupons have a matching payer, receiver, physical door, absolute contact ordinal and payload. C returned to its original one- or two-grant next-payment price and its original next payee after every completed episode. [Registered experiment](PLAN.md) · [Both collar acquisitions](books.json.gz)

The exchanges change the books being compared. Relative to the original pair, nineteen extra episodes cost E 114 extra issues and C 57. E also recorded 19 extra incoming contacts and C recorded 38. The E and C books exactly reproduce the original first episode up through its reset. Each extra episode sends actual work through the target; the first coupon can sit at a vacant C until the second arrives. Clock-motor, side-door and reset products were retired before the recipients could spend them. B and the idle sham made no journal entries. Bounds from the active protocol apply to these periodically probed histories.

**Why the count intervals are exact.** For each C entry the reader finds the latest E motor mark that must precede it and the earliest E mark that must follow. Any gap between those limits respects the induced order on that C entry and the E clock, so it can be extended to a complete ordering of the signed entries. For the middle mark it actually constructs both extreme orderings. It also verifies that each of the two complete one-to-one interleavings of all 313 E and C marks, E first or C first in every pair, is compatible with every signed dependency. Thus the records constrain the whole window while still allowing a shared count progression. They give no physical clock-rate change or elapsed time in seconds.

Run `python -IBS read.py` here to check the count table, clock interleavings and instrument books. In the simulator environment `python -IB acquire.py` repeats the native acquisitions. The complete narrow and wide trial records agree. [Original two-echo count comparison](../README.md)
