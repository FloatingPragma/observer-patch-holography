# What can move without a terminal booking?

The reporting observers can follow a one-unit change across **eight primary contacts** on the Level 202 cut. On one such route a further neighbour reads the difference again. The moving quantity is the difference between two preparations measured by the same sharp load reader. At settlement the same primary services have no remaining sharp move. This gives an exact response table for one family of preparations. It leaves the free particle spectrum open.

[Criteria before the sweep](DESIGN.md) · [Full receipt and named routes](readings.json) · [Parent census](../README.md) · [Native primary service](../../../coupled/coupled_run.cpp)

## What the observers compare

Use run `level202-r7904` of `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At a mutually enrolled primary contact each end can compare its own and the other end's sharp loads (vacancy 0, single 1, double 2), the guard outcome and the resulting loads. The two endpoint receipts reverse the ordering. A later read means a further internal enrolled contact at the final recipient after the last transfer. Contact ranks order records. They supply no elapsed time.

Start from the archived preparation. For each of the 93,721,681 reporting owners, replay with just its initial load increased or decreased by one whenever allowed. These are simulated interventions. The archive supplies the reference, the offers, ballots, ports and contact order. The load-independent schedule follows from `Run::process` and `Run::settle`. There is no terminal exchange or repeated forcing. Map the two histories by the same owners and contact slots.

| Completed transfers | Preparations ending in the reporting set without exiting |
|---:|---:|
| 0 | 112,516,704 |
| 1 | 42,528,706 |
| 2 | 4,967,296 |
| 3 | 600,318 |
| 4 | 47,391 |
| 5 | 3,723 |
| 6 | 222 |
| 7 | 14 |
| 8 | 2 |

Of **160,671,002** legal interventions, **48,147,672** moved at least once and finished inside, **29,484,358** of them with a later internal reading. No completed moving difference returned to its starting owner. We stop **6,626** histories at the first transfer to a buffer owner. The total of 38,780 histories touching a one-reporting-end service includes those exits and contacts where the difference stays inside. The table bounds the completed histories only. The selected examples and their full replay dependencies are internal.

## Which histories can a detector distinguish?

* Change owner 1446750917 from 1 to 2. At rank 4 its peer 1446750925 sees the pair go from (2,0) to (1,1) where the reference stays (1,0). The unit difference reaches 1446750916 at rank 15 after eight transfers. At rank 30 neighbour 1446750919 reads 2 versus 1 there.
* Change 1446750925 from 0 to 1 instead. This time the same rank 4 pair remains (1,1). The first guard distinguishes the two interventions. All nine subsequent affected sharp contacts agree, including the last seven transfers. A detector restricted to those later sharp readings cannot identify the preparation. The earlier records, and potentially weak measurements, carry more information.
* At 1359216646 a change from 0 to 1 stays home through another internal comparison. As a changed-rule control, exchanging the extremes at the first example's rank 4 contact would produce differences (−1,+2). The single-unit tracking test rejects this split despite conservation of total load.
* At 1427772578 a change from 2 to 1 sends a deficit six contacts away to 1427772576. Neighbour 1427772624 sees 1 versus 2 there at rank 42. The trial has a single at both source and recipient. Can the recipient return the source's own five-level code?

For that last discrimination, prepare a maximally entangled reference for the trial single, initially independent of the exterior. Every service touching it is quiet and restores the code with its reference. Other services act only on the exterior. By the [quiet identity and reference calculation](../../../openwave/row_04/material_flight/README.md), the original pair passes a full Bell return with probability 1. At the remote single the reference is independent and maximally mixed. Contracting the same Bell projector gives the single projector divided by 25, hence **1/25** acceptance there and zero at either extreme. The script checks the contraction exactly. These are predictions for a reference test, separate from the actual archived sharp receipts. The travelling load contrast does not demonstrate transport of that unknown code.

## Why the count is exact

The native service sends opposite extremes to (1,1) and leaves every other pair alone. Both outcomes conserve load and are balanced, with endpoint difference at most one. Two balanced integer pairs whose totals differ by one differ on exactly one end by that unit. Apply [SharpFlight.balanced_unit, one_service and common_history](../../../openwave/row_04/material_flight/SharpFlight.lean) with the same schedule in each replay. A contact missing the current difference has identical sharp inputs and outputs. It therefore suffices to visit the next enrolled contact of the current owner, update both pairs and continue at the unique changed end. This remains true if old guards or weak records differ, because the primary sharp transition does not depend on them.

[The sweep](flight.cpp) checks all reporting slots for reciprocity, offers, enrolled order, endpoint agreement, registered input loads, guard outcomes and settled loads. [The independent replay](census.py) also evaluates all twelve legal local signed cases and reconstructs each selected example directly. It takes all downstream enrolled contacts and their complete input dependencies, evolves both preparations in order and checks the result against the sweep. The receipt labels native owner offsets, slots, ports and both input and output pairs.

## What can happen after settlement?

All **123,539,727** internal enrolled contacts (4,009,450 strict and 119,530,277 quiet) end balanced. This conclusion extends beyond the last logged comparison. After any service its endpoints are balanced. Later primary services can change an endpoint only from an extreme to 1, which preserves balance with its old peer. By induction, any repetition of these completed services in any order leaves every sharp reading fixed.

For a separate sensitivity test, perturb one **settled** reporting load by one. Consider only reapplication of the same internal enrolled contacts. An extreme changed to 1 cannot enable any pair. A single changed to an extreme enables just its contacts with the opposite extreme. Whichever of those fires first leaves two singles. The changed source matches the reference again and the new recipient is a trial single, so no second transfer can occur. Among **168,690,943** legal post-settlement changes, **38,376,549** yield one transfer if all those contacts are reapplied. All others stay put. The receipt counts each change once by the number of possible first contacts and sign. For multiple choices the first contact fixes the recipient.

These are conditional statements about repeated services. A trigger for such a repeat has not been established. Of 17,025,009 previously declined internal contacts, **430,803** still pair opposite extremes. For example 1359216802 and 1359216803 read settled loads 2 and 0. New consent could enable a strict service there. This rules out extending the fixed-point inference to arbitrary new contacts. Weak or field excitations without a sharp change, other preparations, dynamics beyond the certified cut and identity across different observer histories require separate readers. The counts give neither species multiplicities nor rest masses.

## Reproduce

Run `python3 -B census.py --verify` here with Python 3.11+, NumPy, a C++17 compiler and the [mounted release](../../../RUNS.md). For a local copy use `--material DIR --manifest FILE` with the material files and the native run manifest. The program checks their hashes and the native kernel, the boundary certificate and the parent census's strict boundary count. Omit `--verify` to regenerate the receipt. The memory requirement for the sweep is about 3 GB. No run data are modified.
