# When can the signed payments and work ranges share a spacetime chart?

On the bounded Level 202, seed-1477 purchase of 97 grants at home 5, each event is one numbered payment or receipt on a named observer’s local page. We verified both ends of all 3,263 transfers among 152 homes. Local page order and each delivery from payer to receiver form an acyclic graph on 6,526 events. To compare two selected pages, the reader follows chains through **all** homes and through pages outside the selected window. For example, a chain from 5 to 16 passes through 14 and 29.

Give the nine priced observers fixed positions in a spatial chart with the measured pair distances. No calibrated times are supplied. In an ultrastatic product with unit signal speed, a causal curve can reach a second event when its coordinate time difference is at least the shortest spatial distance. We ask for the chart to reproduce the signed order **in both directions**. A pair without a paid path in either direction must then be spacelike. Each local sequence must be strictly increasing. The work distances were bought on later copies after the source, weak preparation and intervening probe. Transferring them unchanged back into the source purchase is a separate stationarity assumption.

| Events enrolled in the source purchase | Ordered pairs / all pairs | Bid 6 | Bid 12 | Bid 24 |
| --- | ---: | --- | --- | --- |
| First two signed pages at all nine homes | 123/153 | Fits | Fits | Fits |
| First three signed pages at all nine homes | 284/351 | Excluded | Excluded | Excluded |
| First receipt at all nine homes | 26/36 | Fits | Fits | Fits |
| First two receipts at all nine homes | 118/153 | Excluded | Excluded | Excluded |
| First six signed pages at 7, 18, 35 and 52 | 272/276 | Fits | Fits | Fits |

**A positive 3+1D example.** On the two-page window a single pair of coordinate dates at each site works for all three rulers, with at least 0.05 work-time units of slack on every comparison. In hundredths of one such unit they are:

| Home | 5 | 7 | 12 | 16 | 18 | 25 | 33 | 35 | 52 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Page 1 | 0 | 195 | 131 | 121 | 334 | 226 | 321 | 436 | 531 |
| Page 2 | 5 | 216 | 136 | 126 | 339 | 231 | 326 | 441 | 536 |

Take the product of the [three-dimensional spatial realization](GLUED.md) for that ruler with a time line. These dates embed the **induced order on the listed events**. The other two positive windows have their own rational dates. The zero in the table fixes a coordinate origin for this construction. Observer 5 did not measure the other observers’ times.

**Five pages give a contradiction.** The chain 5#3 → 16#1 → 7#2 → 16#3 requires at least the travel time *L* = d(5,16) + 2d(7,16). Observer 12’s first receipt is incomparable to both ends. Spacelike separation from both would force the same interval to be shorter than *U* = d(5,12) + d(12,16). Instead *L − U* exceeds 0.7081, 0.6925 and 0.7760 work units on the three respective rulers. Allowing each participating range to vary independently by at most a fraction ε could rescue this certificate only if (1 − ε)*L* < (1 + ε)*U*. At least one range must change by more than 14.44%, 15.10% and 17.05% respectively. These are necessary bounds.

The same test works at actual clock-credit events only. The receipts 5#4 → 12#3 → 5#8 → 25#3 form a chain. The receipt at 16#1 is incomparable to both ends. The excess of 2d(5,12) + d(5,25) over d(5,16) + d(16,25) exceeds 0.4234, 0.4512 and 0.3152.

The instrument establishes paid report paths and local order. An absent path need not exclude a signal that *could* have travelled or a dependency the journals do not expose. For example, the fixed-distance chart and the observed three-page chain require at least one additional causal possibility, from 5#3 to 12#1 or from 12#1 to 16#3. If only the positive signed paths must be preserved, sufficiently wide spacing along any topological ordering always suffices for this finite problem. Selecting a physical metric, observer clock calibration, or gravitational response requires further evidence. [Exact signed-order and rational-coordinate checks](causal.py)
