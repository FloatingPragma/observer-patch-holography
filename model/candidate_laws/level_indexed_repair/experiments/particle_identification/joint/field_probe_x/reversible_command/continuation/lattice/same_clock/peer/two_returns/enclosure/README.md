# Which of two intervals contains the other?

**2a and 2b · Two Level 202 placements.** H, X and Y each made and received exactly the same sequence of payments in two releases. When they compared the marks carried by those payments, **X's interval contained Y's in one release and Y's contained X's in the other**. Two separate job bills predicted the shifts. This tests a proposed clock directly. Even a clock with memory of every payment code misses information the returning marks carry.

[Staged predictions](PLAN.md) · [Single branches](books.json.gz) · [Swapped branches](joint.json.gz) · [Timing test on a further release](TIMING.md)

## What the three observers can compare

Use the [same opening and addresses](../PLAN.md) on the width-five patch. P, H and D start with 321 units each. The two middle stations S and F and their leaves X and Y start with one each. All other stocks and all hands start at zero. P pays both branches. D also pays F. P counts groups by receipts from H. H counts payments from P. The two counts agree at the chosen stops. Neither observer uses the order in which the simulator visits stations as a clock.

Each leaf learns the latest H receipt number brought by a payment. H later learns which leaf receipt occurred. For each reported event, H can look up two counts in its own book.

* **k** counts payments from P through the H receipt known at the leaf.
* **q** counts them through H's first receipt reporting that leaf event.

These two H receipts bracket the leaf event by actual deliveries. We register X with H on one copy and Y with H on another. The complete payment histories match between copies, including the order at each receiver. This licenses joining the two comparisons on the same H ordinals. The register is passive. No single H book in this experiment contains both sets of marks.

Give eight units after group 16 and eight after 96 on branch A, or sixteen after 48 on branch B. Write **SAFB** for paying S by schedule A and F by B. **SBFA** swaps the recipients. Both spend 8, 16 and 8 at the same three stops. Here are the planned readings at P 662994 and H 662999. Each pair gives k to q.

| Leaf and receipt numbers | SAFB | SBFA | Separation of outward counts |
|---|---|---|---|
| X 662830, 17 and 35 | 36–39 and 84–87 | 44–47 and 76–79 | 48 vs 32 |
| Y 662980, 33 and 69 | 43–46 and 83–86 | 39–42 and 87–90 | 40 vs 48 |

At P 1728332 and H 1728345 subtract one from each X count and add one to each Y count. Use X 1728330 receipts 17 and 35 and Y 1727670 receipts 34 and 70. All four separations repeat. The bounds on the H count between events extend three contacts either way. Even those ranges are disjoint across schedules for each leaf. The single-branch trials give the same changes on the funded branch and no shift on the other.

## An order test independent of the length of a contact

After inspecting the runs we moved the second Y endpoint back three receipts. Use H's **exact receipt ordinals**, including receipts from other senders. At the first placement these give the following brackets.

| Release | X17 | X35 | Y33 | Y66 |
|---|---|---|---|---|
| SAFB | 72–78 | 176–182 | 87–93 | 165–171 |
| SBFA | 89–95 | 159–164 | 79–84 | 174–179 |

Read across the brackets in time order. In SAFB, X17 precedes Y33, which precedes Y66, which precedes X35. In SBFA the order is Y33, X17, X35, Y66. Both conclusions also hold at the second placement with the shifted Y ordinals. An incoming and outgoing bound can share an H event because both deliveries have strict order.

Suppose each leaf's complete sequence of payment codes fixed its two endpoints' elapsed span in one comparable time. Each span would repeat on the swapped release. Positive local gaps and positive travel would require both X longer than Y and Y longer than X. This contradiction allows arbitrary waits and different time origins. Even one registration suffices for a related test. Choose the H receipts ending the first bracket and starting the second on A. They lie strictly inside the leaf interval on A and enclose it on B. [An earlier comparison](../orbit/PREFIX.md) needed a common early transit.

The conclusion concerns clocks transferred from **payment codes alone**. A rule using the delivered marks, or separately calibrated observer rates, still has room to work. Nor does agreement on causal order give a duration in seconds.

## Which bill predicts the shift?

On separate copies at groups 32 and 72, P and D each buy 360 payments, funding only the shortfall. Let p and d be their savings in fresh grants relative to the free release. The [independent price test](../susceptibility/README.md) gave three saved jobs per eight units at either middle station. One response period takes nine middle issues and three leaf issues, with one unit returning to the middle. P collects on both branches and D on the fast one. This predicts **(p − d)/3 extra periods at X and d/3 at Y** at the two stops.

| Release | (p, d) at 32 | At 72 | At 104 | At 108 |
|---|---|---|---|---|
| SAFB | (3, 0) | (9, 6) | (12, 6) | (12, 6) |
| SBFA | (3, 3) | (9, 3) | (11, 5) | (12, 6) |

Multiply by the [periods](../README.md) of eight and four H contacts. Subtract from the free outward counts in the plan. For example, SBFA at X gives 44 and 92 − 16 = 76. The two early P bills alone give identical answers across releases. Including D predicts all outward counts above, the arrival three contacts later and the preceding return one period earlier. A phase measured only modulo a period would miss every whole turn.

One forecast **failed**. Paying F alone by A saved five jobs at 104 where we expected six. Clearing F and Y alone before purchase restored the sixth at both placements. Waiting to 108 also restored it. The deficit appears in SBFA too. The price applies to work received by the stop, and a payment still in transit matters. A saved grant measures work on this apparatus. Identifying it with the energy of an independently detected excitation remains open.

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) checks both main archives, including repeated controls, through settlement. It reconstructs 351,009 delivered payments, both sets of marks and the purchases. Run `python3 -IBS dates.py` for the [reserved order](pilot.json.gz) and the clock comparison. With the simulation dependencies installed, run `python -IB acquire.py` to regenerate and compare all three archives in both enumeration orders. [Acquisition](acquire.py) checks the two local counts at the stops.
