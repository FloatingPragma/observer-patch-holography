# Which receipts lie between the launch and the axial receiver?

On the bounded Level 202 panel, observer 1338 opens its book and observer 2420 closes its twelfth receipt. Three other observers’ sixth receipts lie between these events. The matched payment books place each one after the opening and before the close. None of the three has a chain of payments to either of the others by their sixth receipt. Could both endpoints lie on one direct light ray in a flat reconstruction that preserves these comparisons?

| Preparation | Opening | Twelfth receipt | Three incomparable sixth receipts |
|---|---:|---:|---|
| Complete Level 3, either receiving priority | 2302 | 2246 | 2254, 2262, 2266 |
| Bounded Level 202 | 1338 | 2420 | 1836, 1838, 1842 |

Use the stock-four panel with three beacons. A local date of two means the sixth receipt at that observer. The calibrated terminal address is $(4,-2)$. Follow bilateral issue and receipt tickets and the recorded order within each book. Keep a panel close if it can be reached from the opening and can reach the terminal close. This gives nine events in a **single copy** of the panel. Mario’s 19 paired reports at the projected boundary pool readings from two arms. The stock-two control resolves only 34 addresses and fails the original calibration. [Clock convention, calibrations and records](../MOVING.md) · [Three-frame clock comparison on the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=paired-front-clocks)

## What the order establishes

For each of the nine events with date $t$ and chart address $(x,y)$, put $i=-y$ and $j=t+y$. Each pair in $\{0,1,2\}^2$ occurs exactly once. On all 81 ordered pairs, a path exists exactly when both coordinates are nondecreasing. This gives an explicit flat 1+1 description of **these nine events** by using $i,j$ as null coordinates. Its endpoints are $(0,0)$ and $(2,2)$. Either coordinate can be positively rescaled without affecting any ordering.

In flat 3+1 dimensions, every event between two future-null endpoints lies on their single null ray. Any two such events must be comparable. Consequently **any shared flat reconstruction that preserves the paths and the measured incomparabilities makes these endpoints timelike separated**. The inference requires the reconstruction to reflect absence of a path in the measured order. Adding an unobserved causal relation or identifying distinct receipts changes that premise. The magnitude of proper time and the propagation speed of an individual particle remain open. [Finite null-interval theorem](../../particle_identification/propagation/ordinary_front/single_issue/absorbers/flight_time/fastest_routes/NullInterval.lean)

Run `python3 -IBS read.py` in this directory. It recalibrates each panel, reconstructs the order from the existing paid books and checks both directions of every comparison. [Reader](read.py) · [Bounded panel records](../moving-202.json.gz) · [Complete sphere](../moving-3.json.gz) · [Reversed priority](../moving-reverse.json.gz) · [Stock-two control](../moving-thin.json.gz)
