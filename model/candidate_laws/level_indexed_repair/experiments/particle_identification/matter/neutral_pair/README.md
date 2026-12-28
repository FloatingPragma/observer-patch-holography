# Opposite local counts recombine into one payable deposit

Relocating one grant between two stations gives **+1 and −1 on separate closed cuts**, zero change outside a region enclosing both, and **one recoverable unit on either preparation**. A real two-grant input can give the same response at the common task receiver, but an independent survey recovers a second deposited unit. All readings come from paid local contacts of the same prepared complete Level 202 sphere. [Registered comparison](PLAN.md) · [All 24 histories](books.json.gz) · [Scored readings](readings.json)

## A paid switch and a common receiver

Write each register as twice its physical triangle number plus its lane. Fix A = 1841 and B = 332 at opposite stations of a six-sided ring. Before release, station 328 receives a single priming payment at credit 1, either from A or from a separate donor 369. Both settings fill exactly the same vacancy. If A pays the prime it advances its ordinary hand by one door. A free science grant at A then takes the upper route in the table. If 369 pays the prime, A's door stays where it was and the same grant takes the lower route. All starting hands and stocks are the same across settings. No further intervention occurs during the scientific release.

| Earlier payer at 328 | Four successive scientific contacts after a grant at A | B's incoming payer on its first credit |
|---|---|---:|
| 1841 | 1841 → 1846 → 1843 → 332 → 345 | 1843 |
| 369 | 1841 → 328 → 335 → 332 → 345 | 335 |

Instead place the same one grant directly at B. B then pays 345 on its credit 0. In the A-release trials it makes the same payment on its credit 1. On every one-unit preparation, 345 receives exactly ticket **(332, side 2, ordinal 1)** on its first entry and first credit. Its compact book is identical across those preparations at a fixed priority. The differing histories can be distinguished in B's own notebook.

## What a closed cut measures

For each preselected region count issues across the entire boundary, subtract incoming transfers, and match both ends of every included contact. Science funding and local occupancy can change inside a region. Positive net outward flux therefore equals admitted units minus the increase in its working inventory. Reading only the positive tickets or only part of the boundary would yield another quantity.

| Region | Scientific grant at A | Scientific grant at B | Difference A − B |
|---|---:|---:|---:|
| A alone, or A with all three neighbors | +1 | 0 | +1 |
| B alone | 0 | +1 | −1 |
| B with all three neighbors, including the final trap | −1 | 0 | −1 |
| Ring and the independent priming donor | +1 | +1 | 0 |
| Same region with trap 345 enclosed | 0 | 0 | 0 |

The negative absolute reading in the third row means the region gained a unit from outside in the A arm. In the B arm the same deposit came from a grant *inside* that region. In both cases the deposited inventory is positive. The comparison records a dipole in differences of flux: opposite, equal local changes after relocating one grant. The two possible routes, both receiver priorities and the enlarged cuts preserve that distinction.

## How much work can be recovered?

After clearance, independently fund trap 345 once. With either one-unit scientific input, 345 then pays **(345, side 1, ordinal 1)** to the vacant task station 350. The task station records it on entry 1, credit 1. In the shuttered scientific control the same standard just fills 345 and sends nothing to 350. On the scientific flight without the standard, 350 likewise receives nothing. The incoming science unit and the independently supplied standard jointly enable the task.

A second copy of the cleared preparation queries **all 18** initially vacant working stations within two contacts of the primed medium. Give one standard at each and let the system clear. The final stock at each queried station is one. Its stock immediately before probing therefore equals its subsequent issue count minus its subsequent receipt count, even in the presence of query traffic. A two-unit release can newly fill at most two successive vacancies; each permanently retains its first incoming unit. Two wider physical collars also reproduce every paid word. On the no-input control the recovered inventory is empty; either one-unit preparation yields precisely **{345}**. Both sources together, or in either serial order, yield precisely **{345, 1852}**. Station 350 still certifies just one task in these double controls. Thus a single task can undercount payable inventory, and a signed difference of cuts can coexist with exactly one actual deposit on each side of the comparison.

Across 24 histories and 48 separately funded interrogations the reader matched 24 prime payments, 128 scientific payments, 20 completed task payments and 120 inventory-query payments. All had working recipients. The whole-sphere statement uses the physical addressing and collectors of the [previous complete-202 outlet apparatus](../../outlets/full/README.md). The prepared exterior is quiescent. Each reached station's side chart and receiver priority were checked against the physical graph; a debit to a missing working station fails the acquisition. The tested charge interpretation remains open: ordinary transport of one spendable unit, together with cyclic local hand memory, explains both the changed cuts and the recoverable work. No calibration connects either sign to an electron's electric charge.

Run `python3 -I -S -B read.py` for the independent ticket and cut reader. Run `python3 -I -B acquire.py` with Python 3.11 or later, NumPy and a C11 compiler to regenerate all 24 histories and both postflight instruments on collars of radii 8 and 10. [Reader](read.py) · [Native acquisition](acquire.py)
