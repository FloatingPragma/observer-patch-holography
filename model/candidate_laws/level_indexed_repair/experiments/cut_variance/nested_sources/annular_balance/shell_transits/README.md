# What do observers record while work crosses the two shells?

On the bounded Level 202 opening 1502, **observer 57 distinguishes two equal-sized earlier grants on its own receipt clock**. In descending caller order, 57 counts two receipt ticks between its payment to 34 and a later payment back from 34 after donor 0, and one tick after donor 3. Both tickets retain their identity. The incoming unit in this order came from caller 19. In ascending order 57 receives its own unit back from 34 in exactly one tick under both preparations.

## Occupation from paired records

The earlier donors were 0 or 3. Additional grants went to 9 and 6 (mask 5), or to 9, 4 and 6 (mask 7). All eight settled preparations from openings 1500 and 1502 matched their original paid books. For each region every adjacent exterior caller funded one full three-door turn. Each unit travelled separately until its first exit, with the exterior held between calls. We repeated the experiment on restored copies with caller order reversed. The funding, service permissions and holding of the exterior are part of the apparatus. [Registered plan](PLAN.md) · [Paid books](books.json.gz)

| Contact region from observer 0 | Entering and exiting units | Issues inside | Mean interior issues per entrant | Connected components |
|---|---:|---:|---:|---|
| Ball 4 minus ball 3 | 45 | 45 | 1 | 15 separate homes |
| Ball 5 minus ball 4 | 60 | 60 | 1 | 20 separate homes |
| Ball 5 minus ball 3 | 51 | 105 | 35/17 | Sizes 2, 2, 2, 5, 5, 5, 7, 7 |

Every incoming boundary contact carried one unit and every outgoing contact one exit. Every home in the region paid once through each of its three doors. Both endpoints recorded each payment. In the combined region the totals were 45 issues on the inner layer and 60 on the outer. The separately tested layers expose additional entrances at their common boundary. On individual flights the exposure varies. On 1502 in ascending order a unit admitted from 104 to 75 made zero inner and one outer issue after donor 0. After donor 3 it made two inner and two outer issues. Reversing caller order gave one inner and two outer issues after donor 0, and zero inner and one outer after donor 3.

## What can observer 57 time?

At each exterior gate, add the dates on its own receipt clock when a unit first exited to it. Subtract the dates on that same clock when it issued an entering unit. The numbers of terms agree at each gate, so each gate can choose its own zero freely. The gate sum can have either sign since returned units can have other callers. A common physical tick size across gates remains a separate calibration.

At 57 on the inner layer of opening 1502 the two inward payments occurred at relative credits (0, 0) after donor 0 and (1, 1) after donor 3. Its two returned payments occurred at credits (1, 2) in both. Its gate sum fell from 3 to 1. This holds for both caller orders and both bystander backgrounds.

| Earlier donor, opening 1502 | 57 issues to 34, ticket 640 | 57 receives from 34, ticket 642, ascending | Same return ticket, descending |
|---|---:|---:|---:|
| 0 | 1915 | 1916 | 1917 |
| 3 | 1916 | 1917 | 1917 |

These are absolute dates on 57's receipt clock. Both tickets have payload 31. In descending order, caller 19 financed that return in both cases. Across all 48 windows it takes one tick whenever an admitted unit returns to its own caller. At every interior stop the unit is reissued at its arrival credit. No further receipt intervenes under the mounted serial service.

A [controlled pause at 34](reopening/README.md) checks what happens when another identified payment arrives at 57 before the held return.

On the same four counted openings, [trains of direct payments](clock_trains/README.md) test a constant rate conversion and fixed travel delays without a turnaround assumption.

## Does this distinguish the historical entropy change?

Comparing backgrounds 5 and 7 at fixed donor and opening gives the same complete observations along admitted paths in every survey. This includes both endpoint dates, ordered bilateral tickets, every inlet's shell exposures, every gate's relative dates and all gate sums. The [earlier entropy comparison](../README.md) moves the historical distinction from cut 5 to cut 4 on opening 1500. Independent positive gate-clock rates, held fixed between those backgrounds, preserve this equality. Home 4, which received the extra historical grant, can distinguish them by the order of payments in its full turn. Its book is the only differing compact book in the outer and combined surveys. Even the complete fresh books match on the inner survey.

These measurements establish directed work, its occupation under this apparatus and local receipt timing. Physical shell volume and proper travel time require independent calibration.

Run `python3 -ISB read.py` to check every flight against the endpoint books and reproduce [the per-inlet routes and gate readings](readings.json.gz). Run `python3 -IB acquire.py` with NumPy to rebuild all 48 windows. Both accept `--area` pointing to the enclosing `annular_balance` directory.
