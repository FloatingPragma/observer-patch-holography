# Identical pulses, different work prices

**2a and 2b · OW-02 and OW-03.** Observer 18 records the same four pulses. Observers 13 and 16 agree on the cost of a job on the blank and each single source. For the pair the job costs **zero extra grants on one trial and four on another**. Even a single decision *after* the last pulse can cause this difference. This is a limitation of using the later price as an energy measurement.

[Native payments](balance.json.gz) · [Delayed choice](late.json.gz) · [Acquisition](acquire.py) · [Independent check](balance.py) · [Blind forecast and control](README.md)

## Hold the total fixed

Settle complete Level 0 opening 1744 with four units per worker and placement 1. Clear a grant at 34 for A, at 37 for B, both separately in that order, or neither. Load 1 at launch and 0 on its second new receipt. Give 32 two grants on its 54th receipt. As in the [local experiment](../README.md), count outgoing payments at 18. Each direct payment from 11 reports its credit. Mark an increase by five or successive increases by four and three. With both sources, 18 marks **241, 247, 253 and 259** in the 24 issues beginning at 240.

After clearance, give two grants each to 33 through 37 to complete the restoration. The job is the [original one](../../../../TWO.md). Send a single probe from 26. Each of 13 and 16 must receive at least three times during that probe. The price counts the fewest extra bids before the probe, allowed at any worker and cleared separately. Values here use the same grant unit throughout.

| Funding at 0 and 1 | Blank price | A | B | Pair | Pair probe receipts at 13 and 16 without bids |
|---|---:|---:|---:|---:|---|
| 368 and 307 | 2 | 1 | 1 | **4** | 3 and 1 |
| 370 and 305 | 2 | 1 | 1 | **1** | 3 and 2 |
| 374 and 301 | 2 | 1 | 1 | **0** | 3 and 3 |

For each preparation **every signed contact at all 38 workers**, the delivered reports in the experiment and both admission positions agree up to the cut at 360 issues at 18. The laboratory and the reserves can distinguish the funding. With the first and last splits even the six no-bid probe routes for blank, A and B are identical. They go from 26 through 25 and 32 to collection. Minimum prices agree, although the sites that achieve those prices can differ. A different question about the funding or the winning bids can distinguish the trials.

Both reserves still pay in full during the comparison. Increasing a reserve at loading changes none of those payments by induction. The measured prefix therefore survives **any** nonnegative additions to 300 each within register capacity. The number of grants *left* can change what happens after depletion.

## Change only one payment after the signal

Start the pair with 300 each. Let everything clear and restore the test at 32. Give 73 units at 0 and one at 1 together. Clear that batch. All earlier payments and even the original funding have been identical. Now allocate **one** unit, clear it and perform the job twice in succession.

| Final unit | First price | First winning bids | Next price | Next winning bids |
|---|---:|---|---:|---|
| 1 | 4 | 2, 3, 22, 32 | 2 | 2, 24 |
| 0 | 0 | None | 3 | 17, 26, 26 |

Use the lexicographically first cheapest sorted bid list each time. The second price refers to that actual residual history. The proof of minimality checks every shorter multiset. [Order independence](../../../../../../../charge/coverage/all_sites/README.md) makes sorting sufficient, since the probe starts after clearance. The replay checks each payment including the bids. Two other delayed splits with totals 68 and 7, or 70 and 5, give successive prices 4 then 3, or 1 then 2.

A price here measures the ability to do a specific future job. The original anchored additivity measurement on its named preparations remains a local OW-02 result. Applying 511 keV to every bid saved does not turn this price into the rest energy of an oscillation. Even subtracting the matched blank leaves the pair with savings of −2, 1 and 2 respectively in the first table.

## A calibration that does transfer within one family

The following condition was found after looking at the outcomes. It gives a finite implication with an explicit domain. Keep opening 1744 and allow additional funding **only at 0 and 1** above the original 300 each. Use fresh copies.

1. On blank, after restoration, the next payments at 34 and 37 would each go to collection. At 18 the next payment would go back to 11. Each observer can infer the next destination from the last recorded issue and the ordinary three-door cycle, or take the reading on a separate copy.
2. The blank price is two. A saves one.

**Then B saves one and the pair saves two.** The same signals at 18 give one pulse per twelve issues on each single and two on the pair in the measured interval. This predicts the two remaining prices given one anchor, the three destination checks and the restricted sources of funding. The double rate still has an explanation as two interleaved trains.

To prove it, write the extra funding as $(m,n)$ at $(0,1)$. Six each restore the doors. The [finite response calculation](../../../../../../../charge/coverage/README.md) suggests using $(m-6\lfloor n/6\rfloor \bmod 162, n \bmod 6)$. The checker independently walks the two grant transitions from **this** opening, verifies 972 distinct responses and checks both successor identities on every representative. It checks the separate restoration block and 300 each through their component returns. By order independence we may count these complete blocks first and test the extra funding before A or B when evaluating the final job. This rearrangement has no timing interpretation.

* The 972 representatives include 357 with blank price two, 107 also pricing A at one, and 41 also pricing B at one. Of the 41 only 33 give the desired pair price. Two cost one, six cost more than two.
* With the two collection checks, eight of the 107 remain. In five, 18 pays 11 next and the B and pair prices are 1 and 0. In the other three, 18 pays 17 and those prices are 2 and 1. The native runs cover **all eight** cases for both priorities, including the winning bids.
* The 972 classes really can matter to this job. Exactly 43 representatives win the blank probe without bids. A translation preserving that set would partition it into cycles of the translation's order. This order divides both 43 and 972, hence equals one. Consequently **any two distinct classes can be separated by a common further funding program and one no-bid yes/no test**. This is a choice of test for each pair. A single binary reading cannot identify 972 classes.

**Control beyond the family.** Add one unit after restoration at any worker from 2 to 37 on all comparison copies. Of 34,992 combinations, 179 pass the same blank and A requirements. Only 159 give both predictions. Even if each listener independently rules out zero on A and every single bid on blank counting both bidding and probe receipts, 11 of 70 fail. For example, with 68 extra at 0 and a final grant at 25, B and the pair each cost more than two. This control is an exact enumeration. It limits the interpretation of the five cases.

## Reproduction

Run `python3 -IBS balance.py`. With the reference dependencies `python3 -IB acquire.py --balance` reproduces 88 preparations with no-bid probes and separately checks the winning bids. `python3 -IB acquire.py --late` checks the eight delayed continuations. Both compare reversed traversal. The source splits and destination test were chosen in a finite search. The additional-worker control and delayed comparison were checked afterwards.
