# Weighing four sources with three outside observers and one inside

On the bounded Level 202 screen, either 0 paid 252 grants, or its three neighbours paid 84 each. Observers 8, 12 and 16 each counted **21 payments on each of their three doors** in both cases. All six exterior observers had identical chronological words. Observer 0 could distinguish the sources. It counted **147 complete turns** on the central purchase and **63** on the surrounding purchase. Combining that one count with the three outside readings also gave the exact four payments on a separate mixed purchase. [Forecast from the door roster](PLAN.md) · [Held receipts](held.json.gz)

| Bounded Level 202 measurement | Ten working stations | After connecting one outer station to the collector |
|---|---:|---:|
| Smallest common purchase giving complete turns for each of the four donors | 84 grants | 693 grants |
| Exterior witnesses' turns in the equally funded central and surrounding experiments | 21, 21, 21 | 168, 168, 147 |
| Turns at 0 on the central / surrounding purchase | 147 / 63 | 1,176 / 483 |
| Squared work range from 0 to station 7 | 13/21 | 59/99 |

Each opening had one resident at each working station. The lab warmed it by paying each station once and letting those grants clear. Then it paid the four single-donor calibrations and held source mixtures on independent copies. At Levels 2 and 3 and on the bounded Level 202 mounting, all 96 predicted sets of door counts matched on two opening seeds. The second seed also reverses service priority and traversal order. These are corresponding local apertures on three screens. Moving the collector changes the common work ruler even before a source is measured. [Independent signed-ticket reader](read.py)

## Why the finite purchase is exact

A turn is one payment through each of a station’s three numbered doors. Let $L=3I-A$, where $A$ counts the reciprocal working doors, and let $g$ list the grants paid in the experiment. If station $i$ makes $h_i$ complete turns, the measured outflow less inflow is $(Lh)_i=g_i$. For a single donor $s$, take $h=qL^{-1}e_s$ and choose a positive integer $q$ that clears all the denominators. The four-source calibration uses the smallest common such purchase. Every donor thereby measures one full column of the previous [limiting work ruler](../limit/README.md) at a finite cost.

The warm-up matters. Each working station records a last issue. If it pays another working home, that recipient must issue later. Its stock stays at least one throughout the warm fully occupied experiment, and every final stock is one. Following last issues therefore reaches the collector. The reader verifies that property directly. Least action bounds every actual number of issues by the proposed complete turns, which restore the original occupancy. Any unused suffix of the proposed turns would have equal incoming and outgoing residual counts at every worker and no residual exit at the collector. At every worker with a nonempty suffix, its final proposed issue uses its warm last door. That edge must carry residual flow to another worker with an unused issue. Following the measured last doors would take this residual to the collector, a contradiction. Exactly the proposed number of payments therefore appears in every journal. This applies to grounded reciprocal apertures with the stated occupancy, funding and rooted last doors. The relation between cyclic routing, rooted trees and the graph Laplacian is established in the rotor-router literature. [Checked residual and whole-turn theorems](WholeTurn.lean) · [Finite least action](../../../../retained_source/shell_balance/Balance.lean) · [Holroyd and colleagues, *Chip-Firing and Rotor-Routing on Directed Graphs*](https://arxiv.org/abs/0801.3306)

## Which source information do the exterior records carry?

The four independent metering runs measure the columns $G_{is}$ of $G=L^{-1}$ in turns per grant. At exterior observer $i$ the weights obey $3G_{i0}=\sum_{s\sim0}G_{is}$. Thus the three exterior witnesses measure exactly the three combinations $g_s+g_0/3$. Their measured three-by-three matrix has full rank on both apertures. Summing these three combinations recovers the total admission. The additional reading at 0 resolves the remaining ambiguity because the corresponding central-column identity has a unit source term at 0. The reader reconstructs all four quantities before revealing the held donor receipts. This argument concerns whole-turn purchases supported on the four named donors.

Moving three grants from 0 to its three neighbours, one apiece, subtracts one complete turn at 0 and leaves the other turn counts unchanged. With total admission $3q$ this gives $q+1$ indistinguishable profiles in the exterior turn counters, even with exact readings. There are 85 on the full aperture and 694 on the shortened one. The midpoint and both endpoints were physically purchased.

## What does the next probe see?

After each purchase cleared, a single separately funded unmarked probe ran freely from each of seven launchers. On **84 matched launches per arm**, the central, surrounding and midpoint purchases all reproduced the blank’s entire subsequent local words, including the numbered exit. A one-grant control changed **61 of 84** routes. The reader follows each pulse from its payer through every receiving and onward issue. The probe record starts at each station's actual local cut. Its prior book, including the central turn count, remains accessible. [Before-acquisition prediction](RELEASE.md) · [Source and probe books](pulses.json.gz) · [Route verifier](signals.py)

This calibrates admitted work and gives a direct test of how much of its history the next signal can detect. The grants in these trials have already cleared when the probe launches. To use this meter for OW-26 or OW-19 requires an independently identified, retained source of inertial or gravitational mass and its effect on light and free motion.

Run `python3 -IBS forecast.py`, `python3 -IBS read.py` and `python3 -IBS signals.py`. In the simulator environment, `python -IB acquire.py` and `python -IB release.py` reproduce the two held archives.
