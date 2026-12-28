# Two messages go around a triangle

Observer 312 sends one marked request at its credit 2037. Observer 564 hears it, marks a reply for 444, and 444 marks a reply that 312 receives at credit **2042**. In the same trial the request also reaches 444, then a reply reaches 564, then an answer reaches 312 at **2048**. These are addressed sequences of reports. Each leg can use intermediate payers. Both source placements give these same returns. [All messages and dates](readings.json)

| Itinerary | First responder hears and issues | Second responder hears and issues | 312’s return ticket | Elapsed caller credits |
|---|---:|---:|---|---:|
| 312 → 564 → 444 → 312 | 564 at 1989 | 444 at 2052 | (371,0,690) | 5 |
| 312 → 444 → 564 → 312 | 444 at 2049 | 564 at 1990 | (371,0,692) | 11 |

## A timing forecast that the return can test

In a [joint broadcast](../broadcast/README.md), each observer marks one outgoing payment. Suppose travel between any two named stations takes a fixed duration for that direction and those units. Give each sender its own launch date in the proposed reconstruction. Sum three differences of reception dates, each taken within one receiver. The dates of the original launches cancel. What remains must equal total forward travel time around the first itinerary minus total travel time around the second.

At 312 the 444 and 564 marks arrive **on one payment**. At 444 the 564 mark arrives three credits after the 312 mark. At 564 the 312 mark arrives one credit after the 444 mark. With the installed modular increment per credit the forecast is **+4**. Under any strictly increasing local conversion of the receipt counts the sign is positive.

**The held return gives −6.** Each relay hears and issues during the same credit, so both measured endpoint wait sums vanish on the installed dials. The first itinerary returns earlier. The opposite signs exclude even a time-independent *directed* delay for each pair with this treatment of the waits. The test requires the same local date assignment across the matched trials. It uses no common clock origin. In the original units an additional wait on the slower itinerary would have to exceed that on the faster one by ten increments to reconcile these numbers. Independently measured sub-credit waiting, motion or changing forwarding paths require their own comparison. Ordinary paid forwarding predicts every word in this experiment. [Finite implications](LoopTiming.lean)

## Did the detector lose the spacing between signals?

We first tagged 564’s departures at credits 1987 and 1989, through different doors. Both marks first appeared on the same payment at 444 and on the same payment at 312. A further control sends three marks through the **same** door of 564. The launches are tickets (564,1,670), (564,1,671) and (564,1,672). The rows give the local credit of each event. [Control selection](PLAN.md)

| Observer | First | Second | Third | What the observer records |
|---|---:|---:|---:|---|
| 564 sends | 2007 | 2010 | 2013 | Three separate launches |
| 491 receives directly | 1968 | 1971 | 1974 | Three separate receipts |
| 724 receives copies | 1958 | 1961 | 1964 | Three separate receipts |
| 312 receives copies | 2069 | 2069 | 2070 | Two marks together, then the third |
| 444 receives copies | 2080 | 2080 | 2080 | All three on (381,1,695) |

At 444 any prediction of the form “launch date plus one constant” must miss an endpoint by **at least half the source span**, or three of 564’s installed increments, for every choice of relative origin. If a receiver instead assigned a redshift from the spacing of individual arrivals, this same source would give a unit period ratio at 491 and 724 and zero received interval at 444 on their installed hands. The combined payment identifies three distinct launches. It supplies no resolved period measurement at 444. Muting a launch erases precisely its bit in the native books. These observations test the timing instrument. Attributing a change to gravity would require a calibrated propagation law and a reproducible source-dependent difference.

## Where the ten-increment discrepancy entered

For each directed pair, compare its two receiver dates on the same receiver clock, and subtract the difference of its two departure dates on the sender clock. Clock origins cancel. This gives the change in the elapsed transfer duration in a reconstruction using the common installed modular unit. The first legs out of 312 repeat the original launch. The two later legs via 564 first change by −2 (564→444) and −1 (444→312). In the reverse itinerary they change by +1 (444→564) and +6 (564→312). Thus the difference of the two corrected sums changes by −10, accounting for the shift from +4 to −6.

**A held period at 312.** The +6 on the last leg identifies a second train to test. In the joint run, 564 issues ticks 1987, 1990 and 1993 through door 2. At 312 the first two marks arrive at 2039 and 2048. Extending the period ratio of 9/3 to the third mark predicts **2057**. The actual receipt is **2052**, five local increments earlier. The two successive period ratios are 3 and 4/3. Observer 724 reads gaps of four then two, and the first payee 643 reads five then three. These readings use the same launch identities and positive local stamps. The law's routing and handling reproduce the varying pulse spacing with no fitted redshift parameter. [Readings](readings.json)

**2a and 2b · Reproduce.** The files contain fifteen native trials per placement on bounded Level 202 opening 1501, with the original probe grants and the same sixteen continuation batches. The [reader](verify_loop.py) derives both relay turns from incoming marks and reconstructs every marked word from the paid order. Run `python3 -I -S -B verify_loop.py` for the [saved books](loops.json.gz) or `python3 -I -B run_loop.py` for [native replay](run_loop.py) with NumPy and a C compiler. The two-launch and same-door controls were chosen after inspecting the earlier histories.
