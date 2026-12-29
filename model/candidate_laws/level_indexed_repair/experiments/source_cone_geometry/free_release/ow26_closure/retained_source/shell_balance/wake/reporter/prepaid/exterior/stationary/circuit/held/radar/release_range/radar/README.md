# One observer sends radar to all three positions on the released flight

From a fixed station, **27**, a pulse comes back in **2, 5, 2** of that observer’s receipt increments at the three cuts of the B3 release from 20. Reversing the release gives **5, 2, 5**. These are round-trip readings on 27’s single clock. The original B/C source work prices, 1 and 2, survive every one of these returns. At each cut an independent bid verifies that the enrolled target can perform a job without further funding. [Release and source prices](../../carrier/README.md) · [Independent work ranges at the same cuts](../README.md)

### How the departure and reflection are identified

At each cut take a fresh copy. 27 receives six grants. Observer 20 waits for the **first direct payment from 27 after that cut**, then arms the outgoing seal on its own record. When the enrolled target is 20 this receipt is the encounter. When the target is 23, the seal continues on 20 → 23. On receipt the target arms a second seal and admits two grants. 27 dates the first incoming receipt carrying the reply seal. Both ends of every transfer agree. The first seal descends from a single identified issue at 27 even when a relay receives other copies before paying. This matters on the last parked exposure: three direct payments from 27 have reached 20 before its marked issue to 23.

| B3 release and observation procedure | Target stations | 27’s issue credit → return credit, in three separate shots | Receipt increments |
|---|---|---|---|
| Ordinary release from 20 | 20 → 23 → 20 | 1→3, 1→6, 2→4 | **2, 5, 2** |
| Ordinary release from 23 | 23 → 20 → 23 | 1→6, 1→3, 1→6 | **5, 2, 5** |
| Park the job at each cut of the release from 20 | 20 → 23 → 20 | 2→3, 2→6, 2→3 | **1, 4, 1** |
| Park the job at each cut of the release from 23 | 23 → 20 → 23 | 2→3, 2→3, 2→6 | **1, 1, 4** |

**What did the pulse encounter?** In the ordinary six shots the target’s first new entry is an outgoing payment. The one payable job there at the release cut has already paid away before the pulse arrives. Thus the echo identifies the resting station that the job occupied at that cut. The three copies sample positions on the same independently recorded free flight.

Of the 366 ordinary programmes per collar, 342 queried an initially payable target, with all 320 successful arrivals following its first payment and 109 of the 266 echoes preserving the source prices. The only two ordinary returns from a target that had yet to issue came from the captured deposit at 124, where another job cost one grant and the vacancy comparison had changed.

The parking control tests co-location directly. The mounted instrument holds the target's issue permission until it hears the pulse. Its initial job is still available there at the encounter and its book contains zero intervening issues. All other eligible stations are offered ordinary single issues in index order. In a paired control the identical queue also permits the target to issue. That gives **1, 3, 1** and **4, 1, 4** for the two releases; the job has again paid away in all six encounters. Parking is supplied apparatus. No claim of a freely travelling reflecting body follows from a response by a parked station.

### The same reflector can return one tick or four

Compare the **first and last** parked shots of the release from 23. The source, enrolled occupied reflector, and funding agree. Both use **27 → 20 → 23 → 20 → 27**, with departure at credit 2 on 27’s clock. The returns arrive at credit **3** and **6**. On the first cut 23 issues its reply immediately after receiving the pulse. On the last cut it first pays 16 and 18. Neither case has another incoming receipt on 23 before the relevant reply issue. The final legs are the first and second 20→27 tickets, respectively, in the different shots. This measures how much local waiting can be invisible to a receipt counter.

If each receipt interval at 27 has the same proper duration $P$ on both copies, and local entries have strictly ordered dates, the first total latency is between zero and $P$. The second is between $3P$ and $4P$. Their difference exceeds $2P$. This bounds the **whole echo** under that calibration. The reflector and its relays have yet to measure their proper waiting durations. A fixed station separation with changed waits remains compatible with the readings. A proper radar range would require an independently timed signal and a bounded turnaround.

**Other controls.** With the same B3 release from 20, one preparatory grant at 115 gives **2, 6, 2** on the uniquely registered instrument. A weaker broad pulse with two grants at each end fails to return from 23 on the first and last cuts of the reverse B3 release. In a broad-pulse control, delaying target funding by one target receipt changes its middle echo from two to three ticks at 27. With C3 and the blank, the six-plus-two grant broad pulse gives **2, 5, no return** on 20 → 115 → 124. At 124 more fuel produces a return in 12, by which time the original vacancy comparison has changed. At this third cut 124 retains the delivered unit; a signed bid there costs one new grant. Direct broad pulses sent by B itself at station 25 also produce returns on both B3 flights, after the vacant C site receives funding. The weaker and broad instruments use the receiver’s first acquisition to identify each relay. Additional copies of a seal can reach those relays; the table uses the separately registered single departure.

Run `python3 -ISB read.py` to verify all bilateral tickets, the source window and the work bids. With the reference environment, `python3 -IB acquire.py` reproduces both bounded Level 202 collars, widths 14 and 18. Each collar tests 390 programmes, including 98 without a return. [Complete records](books.json.gz)
