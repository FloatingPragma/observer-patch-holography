# Exact shared reports at seven beacon launches

At the first Level 202 launch the central catalogue and the beacon’s cited previous catalogue share **89** origin reports. By the last launch they share **5,119**. The earlier one-sided certificate placed the first count at or below 110 and the last at or above 3,255. An independent reconstruction of both participants’ seven catalogues establishes the exact counts. [Counts and release digests](overlap.json) · [Reproduction](overlap.py)

A shared report identifies a native origin and its sharp-load reading. Let $C(v)$ be the sender’s catalogue at its local launch version and $B(v-1)$ the beacon snapshot that the sender consults. The two owners share an enrolled gateway. If an origin has reached the beacon by its version $v-1$, the sender can receive its report by version $v$. If the sender already knows the origin through another supplier it still has the same report. Consequently $B(v-1)\subseteq C(v)$ and their overlap is exactly $|B(v-1)|$. A first-arrival count through the beacon slot can be smaller because another gateway may have supplied the report earlier or won a tie. [Native versioned rule](../../../../SPEC.md)

| Sender’s local launch version | 9 | 18 | 27 | 35 | 44 | 53 | 61 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 13, sender and past beacon | 82 | 351 | 803 | 1,385 | 2,213 | 3,197 | 4,295 |
| Level 202 radius 3,000, sender and past beacon | 89 | 399 | 938 | 1,613 | 2,588 | 3,843 | 5,119 |

The experiment also distinguishes which two records the observers compare. At the beacon’s next acceptance $B(v+1)$ it can read the sender’s $C(v)$, so the overlap at this pair of records is $|C(v)|$. At Level 202 those acceptance comparisons run from **110** to **5,241**. At Level 13 they run from **97** to **4,393**. The receipt separately gives the intersections at equal *local* version numbers. These are three different comparisons. A global timestamp plays no part in any of them.

For Level 13 the sender is 0 and the beacon is 268435456. For Level 202 these are address offsets 1597151118 and 1597151106 on the run’s published base. The check visits a bounded enrolled neighbourhood about each owner through the last tested version, reading reciprocal ranks, enrollment, local ingress slots and native origin values from memory-mapped preparation files. It recovers the full deposited central prefix, including the selected supplying slot on every tie. It then reconstructs the beacon’s local catalogue through the same window and verifies both inclusions at every launch and all common sharp values. [Acquisition](overlap.py) · [Underlying clock and signal experiment](../README.md)

The past-snapshot counts grow by factors $4295/82$ and $5119/89$. Interpreting this count as a spatially extensive quantity at constant density, and assuming one shape-preserving three-dimensional cell measured by the echo separation, would require length ratios **3.742** and **3.860**. The independently commissioned double-hand echo comparison bounds the first-to-last scale ratio near 1.012 **on its constant positive expansion-rate, prompt comoving-beacon interpretation**. Under those same shape and range assumptions the density would instead have to grow by factors of at least **50.58** and **55.50**, respectively, using the stated joint clock coverage. The new calculation sharpens the test of that specific identification. It supplies neither a conversion of all journal reports to a spatial entropy density nor comoving geometry or cosmological acceleration on the production law. [Earlier conservative bounds and theorem](readings.json) · [Shape and density identity](VolumeBridge.lean)

With the release mounted, reproduce from the research checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.volume_bridge.overlap
~~~
