# Two reversible routing settings on a travelling surplus

**On a prepared complete Level 202 sphere, two physical switches change which observer receives a single freely moving unit. Their order is measurable.** With the source at station 672, switch S followed by T leads to 1850’s first receipt. T followed by S leads instead to 328’s first receipt. Each order changes the outcome on all three separately enrolled inputs. Two applications of either switch recover every input’s calibrated output position on a single uninterrupted passage. All 72 exposures were read independently from the original tickets and reproduced on two nested physical neighborhoods. [Paid books](books.json.gz) · [Verified first receipts](readings.json)

## What was prepared and what was measured

Every working site on the complete sphere starts with one resident, an empty notebook and blank source marks. Add exactly one unit at 672, 952 or 2040. Station numbers here are twice the physical triangle address plus the lane. The three fixed terminals are 1861, 328 and 1850, called positions 0, 1 and 2 respectively. The readout is the first actual receipt by any of those observers, at that observer’s credit 1. Its sender and receiver agree on the directed ticket. The first terminal to receive is unambiguous because only the station holding the surplus can fund the next payment. All native booked payloads were zero.

Four six-station circuits are connected by five disjoint fixed routes. The first and third cells switch positions 0/1, and the second and fourth switch positions 1/2. In each cell the active setting changes two ready doors. Its four other hands, the connecting paths, terminal seats, stocks and ordinary service stay fixed. A position outside the selected pair bypasses the cell. The laboratory chose the circuit geometry, their interleaved entrances and exits, the funding and all switch settings in the opening. Exposures start afresh. After emission the ordinary public kernel issues every ticket, with no further grants or permissions. [Physical layout and exact hand settings](layout.json) · [Opening, controls and acquisition](acquisition.py)

| Active operations in transit order | Terminal after emission from 672 | From 952 | From 2040 |
| --- | ---: | ---: | ---: |
| None | 1861 | 328 | 1850 |
| S | 328 | 1861 | 1850 |
| T | 1861 | 1850 | 328 |
| S then T | 1850 | 1861 | 328 |
| T then S | 328 | 1850 | 1861 |
| S then S | 1861 | 328 | 1850 |
| T then T | 1861 | 328 | 1850 |
| S then T then S then T | 328 | 1850 | 1861 |

Each repeated operation uses another physical cell separately calibrated on the same three inputs. For the two compared orders, the same second cell implements T. Activating S in the first versus the third cell places the exchange before versus after T. All 16 switch words confirmed the compositions, including those where an input bypasses an active cell. S and T are each their own inverse on these positions. The two ordered products have mutually inverse measured tables. Their four-operation composition shown above implements the same position map as T then S. No unit was fed back through a previously used cell to test that cell on its altered hands.

For example, in S then T the emission from 672 reaches 1850 by ticket 1 from 1845 on side 2, after 30 payments. In T then S it reaches 328 by ticket 1 from 1841 on side 0, after 42 payments. In S then S it reaches the original calibrated terminal 1861 after 23 payments, compared with 39 there when all cells are inactive. Thus recovering the position still leaves a different observer history.

## Controls and physical scope

Each cell was also operated with just one of its two designated hands changed and every other cell inactive. All eight altered preparations lost the ability to distinguish two of the three input positions at the terminals. For example, with just one hand changed on the first cell, 672 and 952 both deliver to 328 while 2040 delivers to 1850. Changing the other hand alone merges the first two at 1861 instead. Terminal identity, all three emitters and all failed bijections are retained. [Independent reconstruction](read.py)

The search used the cyclic order of a physical station’s three neighbors, then sought four disjoint actual six-station cells and compatible connecting routes. The 83 installed stations and every subsequent transfer checked against the physical Level 202 contacts. Both collars of radii 16 and 17 reproduced every book. One resident elsewhere cannot issue, so induction along the actual funded path lifts each prefix to the prepared complete graph. No population claim for the ordinary stock-four opening follows. [Layout search](design.py) · [Complete-sphere contact calculation](../../sphere202.py)

The resulting transformations are classical permutations of three distinguishable travelling position alternatives. Their measured failure to commute does not require an optical phase, a noncommuting measurement algebra or a non-Abelian gauge field. No coherent sum, photon energy or helicity appears among the recorded observables. The single-unit input contributes one funded flight per exposure. The three terminal positions do not count three particle species. [Particle measurement index](../README.md)

Reproduce the layout with `python3 -B design.py` and the 72 native exposures with `python3 -B acquisition.py`. Run `python3 -I -S -B read.py` to trace every unique funding line through both sides of every paid ticket without loading the simulator. [Registered comparison](PLAN.md)
