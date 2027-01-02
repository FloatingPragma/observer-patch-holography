# Which observations force a single free flight? [OW-04]

**1 and 2a · Worker 25, credit 77.** On the single release at 9, worker 25 receives from 26, pays 8 and stays quiet at its next eligible visit. If it spent its last unit then, 26 would receive an extra unit at the same service in which 5 pays 8. There would be two moving excesses and a vacancy at 25. What else could observers measure to decide this without using a single flight as calibration?

**All 703 distinct pairs of releases leave exactly this decision open** for a worker that can remember the two marks on an incoming packet. One additional preparation, simultaneous releases at **3, 4 and 6**, supplies that quiet response. Together they force every single flight on this opening, even for arbitrary deterministic use of the entire local payment history and the specified packet fields. A separate test transfers the result across openings with less memory.

[Reference law](../../RULE.md) · [Earlier single-flight test](../free_persistence/README.md) · [Known single releases](../charge/coverage/signed_exits/arrival/README.md) · [Scorecard](../../SCORECARD.md)

## What the observers can test

Level 0, placement 1, four units per working register, ordinary intake priority, cleared seed 5007. Workers 0 through 37 all have balance one. Each test uses a fresh copy. Give one unit to each named donor together, then no additional funding, guidance or intervention. Each debit transfers one unit through the ready door. The hand advances cyclically. A working receipt advances the receiver's own credit by one. The collector absorbs. Use the alternating services, ordered delivery, packet updates and clearance after two empty services of the [implementation](../../service.c). Keep those features fixed.

Vary the **number of issues** at each eligible visit, decided once before the first issue. Allow any legal deterministic choice from zero up to three and the available balance, including spending the last unit. No independent changes of stock or labels. The same rule applies to every preparation in the comparison. The opening and the local grant plus working receipts minus issues determine the current balance. The service number, idle visits, remote grants, future inputs, laboratory instructions and hidden memory outside the listed inputs are unavailable to this rule.

The laboratory observes responses at eligible visits on stopped copies, **including zero issues**. A signed book by itself need not distinguish an empty visit from no visit. This protocol supplies that comparison, with ordinary and reversed worker traversal checked against one another. No duration is inferred from the stops.

## Every local payment and the incoming marks

The [training trials](pairs.json.gz) start with the same cleared books as the singles. At each worker use its identity, whether it received a local grant, and the full subsequent sequence of outgoing doors and incoming slots. For each incoming slot retain the sender's two transmitted clock marks and ten page values. All packets have mask 31. The entire earlier prefix is fixed at that worker. Its local credit, the packet labels, ordinal on each contact, ready door, retained marks and pages, and the payload of any issue follow from these inputs. This class does not grant access to other laboratory or device fields.

[The reader](history.py) reconstructs every proposed choice from increments of the issuer's book between stops. It verifies the signed words and the digest of both mark and page arrays before every service. It rejects any two different responses on identical local histories. In the 703 pairs there are 44,975 half-services and 15,682 different histories. The extra triple has 51 half-services.

1. With only signed doors and local grants, the pairs cover all 696 histories used by the singles.
2. With the received payloads included, the singles use **1,363** histories. The pairs cover **1,362**. The missing case occurs only on release 9. Worker 25 has no local grant. After clearance it receives once, from 26 on incoming slot 1 (zero based), then issues once through door 2 to 8. Its credit is now 77 and its version 157. On the pairs the same local word before a visit occurs with marks (100,98) and (101,99). On the single it occurs with **(102,99)**.
3. A competing rule agrees with every pair. At 25 on that precise local word after the common prefix, with the first incoming mark 102, pay one instead of keeping one. It sends 25 → 26 alongside 5 → 8. All earlier words are unchanged. The selected triple tests exactly the missing full history including the ten page values. Its observed response is zero. That rejects this competitor and every other choice at that history.

**Why the implication is exact.** Begin each solo copy with the known books and one local grant. At the first visit of each worker, read its response from the plural experiments using its actual local prefix. Induct on committed services. If earlier payments agree, the common delivery rules give identical prefixes, including incoming marks and pages. Each visited prefix has an observed response. Therefore the payments at this service agree too. The replay encounters 741 distinct active histories, each paying once from two, and 622 quiet ones, each paying zero from one. It uses no solo response to fill the table.

At each cut there is exactly one working excess until it leaves. A single transfer moves the excess to its receiver or ends the flight at the collector. A worker visited infinitely often as payer would use every one of its doors infinitely often. Every worker has a directed path to collection, checked from the contact roster, so an infinite flight is impossible.

All 38 predicted books agree with the [earlier records](../charge/coverage/signed_exits/arrival/books.json.gz), including the local receipt dates of **1,841 working arrivals** across **1,879 issues**. All issued packets agree on sender, two marks and ten page values. This is a retrospective test. The singles were known and the triple was selected to fill the one gap.

## A second proof using independent openings

[This reader](read.py) restricts the response to worker, balance, ready door, retained label mask and last signed slot. It transfers across preparations. It uses 5007 only for initial conditions, controls and evaluation. The following three comparisons force the same complete flights.

* **Balance one.** At clearance each worker had an eligible quiet visit with no further input. The last signed slot is the preceding outgoing door, mask 31. In the [ordinary openings](../charge/junctions/return_probe/held/calibration.json.gz) from 5000 through 5063, excluding 5007, 113 of the 114 worker and ready-door combinations occur at clearance. Only (34,1) is absent. Continue in seed order with a limit of 256 attempts, stopping at the first match. [The eighth opening](continued.json.gz), 5071, gives 54 receipts and 57 issues at 34. All 114 are now forced quiet.
* **Balance two after receipt.** Compute four plus credits minus debits immediately before an issue. Require a receipt immediately before that issue and either a receipt or the end immediately after it. There could be no earlier issue in this visit and a second issue would appear adjacent. A silent visit before the observed payment cannot change any input to the rule. The 71 independent openings give 43,951 full-mask examples covering all 324 possible worker, ready door and previous incoming slot combinations at least 21 times each.
* **Balance two after a grant.** The previous entry is an issue. On each of two parities choose the seed covering the most still missing clearance doors on that parity, breaking ties by smaller seed, until all are covered. On each fresh settlement fund the 19 workers of just that parity together. A worker of the other parity initially stays quiet by the first comparison. Each funded worker must therefore have its first visit before it could receive a payment. [Fourteen trials](lane.json.gz) give 266 isolated single issues covering all 114 starts. An issue followed by a receipt or the end excludes spending both units.

These are all possible local inputs on the solitary flight. The proof now proceeds one handoff at a time. No response at three or more units is needed.

**Controls.** The 5007 opening by itself contains 633 isolated balance-two issues and visits only 100 worker and door combinations at balance one. Spending the reserve just at (19,1) preserves that opening. On release 0 after 0 → 3 → 12 → 15 → 10 → 19 → 10 → 1, it adds 19 → 30 alongside 1 → 4. Seed 5003 rules this out at clearance. Conversely, paying twice at worker 0 with two units, door 0 and a preceding issue preserves all 72 openings without grants. It sends to 3 and 11 at the start of release 0. The group grants exclude that response. The reader uses ordinary service to reconstruct the rival controls separately from the inferences.

## Replay and scope

Run `python3 -IBS read.py` and `python3 -IBS history.py` here. With the reference environment run `python3 -IB acquire.py`, `python3 -IB lane.py` and `python3 -IB pairs.py` to compare the native acquisitions with the archived data. [Extension](acquire.py) · [Group starts](lane.py) · [Stopped plural trials](pairs.py).

The result identifies one persistent *excess*, without assigning identity to either unit at a worker. It establishes free propagation through collection on these preparations. It supplies no minimum range after arbitrary earlier funding, survival after absorption, rest mass, quantum field or spacetime trajectory. A controller told the number of grants elsewhere could trivially condition its answers on being in a single trial. The locality of the tested response matters.
