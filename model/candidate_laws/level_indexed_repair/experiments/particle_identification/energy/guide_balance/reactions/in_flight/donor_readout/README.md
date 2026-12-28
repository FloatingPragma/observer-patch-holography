# Two receipts identify both donors at capture

Observer 1841 identified which of six donors funded each of its first two receipts and whether the release was joint or serial in **72 of 72 paired flights**. The observer used the payer and the four provenance bits delivered on each credit. The six donor marks are supplied laboratory labels. Six short-guide solo trials calibrated them. The prediction also used the destination exchange previously measured for joint releases. The marked trials preserved every ordinary payment, every compatible funding assignment and the locally dated work of the captured units. [Recorded predictions and controls](readings.json) · [Earlier exchange measurement](../../../README.md)

## 2a · What 1841 hears

| Payer on a solo flight | Donors and solo masks |
|---:|---|
| 1846 | 2027 gives 3, 2011 gives 12 |
| 1888 | 1835 gives 5, 1913 gives 10 |
| 328 | 1875 gives 6, 1977 gives 9 |

Consider the short guide. On a joint release, 1841 first heard mask **7 from 1888**, then **7 from 1846**. These neighbours narrow the choice to the first two rows of the table. Of their four possible donor pairs, only 2027 and 1835 give the union 7. Both signals already carry that union. On a joint release the two donors exchange their solo destinations, so 1841 attributes its first receipt to 2027 and its second to 1835. When 1835 released first and 2027 released after 1841's first credit, the same neighbours paid in the same order. This time their masks were **5 then 7**. The receiver identifies a serial release in the order 1835, 2027. No other book is an input to either decision.

We fixed this rule before acquiring the donor-marked records. All 24 joint and 48 serial trials gave the predicted release type and ordered donors. The rule applies to both outlet lengths. Independently matching the two ends of every ticket and enumerating the grant accountings gives exactly one ordered donor assignment in each trial. Every compact book loses just its payload bits under the blank comparison. The underlying funding and all physical histories through capture therefore agree. [Plan](PLAN.md) · [Bilateral records](books.json.gz) · [Independent reader](check.py)

### What the captured work buys

At the same marked capture, admit zero or one fixed extra unit at 1841 and read its first batch of new payments. With the one-unit preload, no arrivals, one arrival and two arrivals buy respectively zero, one and two new tasks. Without the preload they buy zero, zero and one. All **228** extraction tickets across 172 continuations match the unmarked standards in payer, payee and previous local clocks. The outgoing tickets carry the merged donor mask. After the pair has pooled its receipts, that mask gives no individual assignment of a particular donor to a particular outgoing task. [Extraction calibration](../../../README.md#the-work-reading)

### Where attribution fails

- With both alternatives of each inlet marked alike, four answers remain compatible with the same receiving book in every paired trial. With blank donors, four answers agree in 24 trials and eight agree in 48, even when 1841 knows which guide was mounted. Interchanging the two marks at inlet 0 makes the fixed decoder wrong in all 48 affected trials.
- Running the [two funded probes](../README.md) changes what can pay for the arrivals. Of 24 trials, the decoder rejects 15. In six it returns one of several compatible assignments. In three its answer is impossible. In one long-guide serial trial 1841 hears 3 from 1846, then 7 from 328. The passive decoder reports 2027 then 1875. Donor 1875 received no grant. The second receipt can draw on 1835 or the probe at 1896. The same supplied labels remain present throughout.

### Why four bits suffice, and when three fail

Every pair of inlets has four distinct unions of the calibrated donor marks. For every candidate pair its union differs from both individual marks. Thus the two local payloads distinguish a joint release from a serial one once the pair of payers is known. The observer needs no notebook of intermediate delivery times.

There is a lower bound for this apparatus with fixed marks placed only on the six donors. Propagate sets of donor names through the actual paired tickets under the law's union rule. On every joint trial, both receipts have both names in their causal origin. On every serial trial the first has only the first donor and the second has both. This establishes the response for *any* donor-only assignment of bits. For each pair of inlets the four joint unions must be distinct to distinguish their four donor choices. If the serial release with first donor X gives the same two payers as the joint release, their union must also differ from X's mark. Across these two guides the matching serial can start at either inlet for pairs 0/2 and 2/4, and at inlet 0 for 0/4. The reader checks every one of the **21,952** three-bit mountings up to swapping the donor names within each inlet. Every mounting violates a necessary condition. Other detector sites, clocks or additional exchanges would define a different instrument.

For OW-02 and OW-30 this places source attribution and calibrated total repair work at the same named receiver. The six donor labels identify prepared sources. A physical recoil scale, velocities and a species identification independent of the labels remain open. Run `python3 -IBS check.py` to verify the archived records. `python3 -IB acquire.py` repeats the native acquisition. `python3 -IB acquire.py --collar 5` reproduces the same books with the larger enclosing patch.
