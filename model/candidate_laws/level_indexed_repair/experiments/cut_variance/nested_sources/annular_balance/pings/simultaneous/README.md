# Does simultaneous funding change how long an annular observer waits?

Give two distinct stations one fresh unit each before ordinary service resumes. On the two previously cleared Level 202 banks, **all 35,728 common annular events retain their ticket, payload, local credit and journal entry**. The native rule ran to clearance on all 595 possible launch pairs on each bank. Source masks 2 and 3 refer to the earlier funded preparation at opening 1500. [Source controls and single launches](../README.md)

| Comparison across the two earlier source preparations | Result |
|---|---|
| All working journals agree throughout the fresh clearing | 529 of 595 launch pairs |
| At least one of the 35 annular observers records a difference | 57 launch pairs |
| Same request and first subsequent direct reply, both matched by directed ticket | 8,928 pairs |
| Reply is the responder’s very next recorded action in both arms | 3,514 pairs |
| Same request and any later direct return | 9,685 matched pairs, with caller intervals ranging from one to seven ticks |

In each of the 577 different annular books, one observer’s fresh entries in one arm form an exact prefix of its entries in the other. For example, after simultaneous grants at 1 and 34, observer 1 begins on credit 1921. Its three entries in mask 2 also start its seven-entry book in mask 3. In 55 of the 57 changed launch comparisons, one station receives an additional ticket on mask 2 and another receives an additional ticket on mask 3. In the other two, only mask 3 has an additional annular receipt. Nine more launches change records only outside the annulus.

For the broadest reciprocal comparison the responder must receive the request on its own journal before issuing the direct return. One return may occur in comparisons with several earlier requests. All four endpoint credits agree across banks on every matched pair. Another 385 pairings occur only on mask 2 and 360 only on mask 3. An absent pairing supplies no second duration. The result covers these two openings, launches and observers. [Counts and local windows](readings.json)

**A control that changes a measured duration.** On either bank, release one unit at 57. Observer 57 sends its door-1 ticket 640 to 34 at credit 1914. Observer 34 receives on credit 1919 and returns door-1 ticket 641 on its very next entry, still at credit 1919. Observer 57 receives the return on credit 1915. When 36 and 57 are funded together, the same request leaves at 1914 and 34 records the same consecutive entries. Now 57 receives ticket 640 from 36’s door 2 at 1915 and then the reply at 1916. **The same detector reads one tick and two**, with the additional tick accounted for by a recorded payment. A second control at 11 gives one and three ticks when launch 2 gains a second donor at 11. Both controls were selected from the observed comparisons. Physical range still requires independent signal and clock calibration.

The [acquisition](acquire.py) reproduces the enrolled clearances with the original C service, adds both grants in one batch at the two opening journal pages, and verifies restoration of every working stock with two units collected. The [reader](read.py) matches payer, door, absolute ordinal and payload at both endpoints and reads each endpoint’s own credit and page. Run `python3 -ISB read.py` for the detector and `python3 -IB acquire.py` with NumPy and a native compiler for the complete C replay. [Archived native journals](simultaneous.json.gz)
