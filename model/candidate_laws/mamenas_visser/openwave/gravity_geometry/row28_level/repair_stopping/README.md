# Can shared repairs tell a whole sphere when to stop growing?

**The gateway records predict local refinement requests accurately, but the tested rule continues past any proposed physical stopping level with overwhelming probability.** A second rule that counts every active contact comes close to the fraction required by the price equation. It still overspends the budget, and the resulting mixed mesh violates the uniform screen premise. This is a test of two explicit stopping mechanisms. The native campaign supplies fixed boards at six depths. It does not itself refine a board when a booking occurs. [Design fixed before reading the held counts](DESIGN.md) · [Published physical-screen hypothesis, lines 1–12](../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L1-L12)

## What the observers do

Each triangular cell shares three external gateways with its neighbors. The two endpoints record their protected sector labels and the same sequence of four comparison signs. A cell requests the next refinement if any gateway with **opposite sector labels** records at least one negative sign. This is a public event with a known comparison probability. Two observers who agree that their sectors differ agree on the comparison. Counting opposite sectors therefore imposes no assumption that the observers have inconsistent descriptions. The proposed rule honors all such requests using the smallest permitted whole-sphere enlargement. If there are no requests, it stops. [Formation protocol, lines 34–48](../../../../../../experiments/mamenas_visser_formation/README.md#L34-L48) · [Endpoint comparison and shared draws, lines 29–61](../../../../../../experiments/mamenas_visser_formation/execute.cpp#L29-L61)

Under the registered independent initial heralds, a gateway has opposite labels with probability $1/2$. Given opposite sectors, each fresh SWAP comparison is fair after any earlier internal history. Its probability of triggering at least once in four visits is $15/16$. Thus the edge mark has probability $15/32$. Each physical gateway port belongs to one external edge in the declared construction, so distinct edges have independent sector pairs and sign draws. Write $r=17/32$ for the unmarked probability. A triangle requests with probability $1-r^3=85.0067139\%$. Adjacent triangles disagree in their requests with probability $2r^3(1-r^2)=21.5235651\%$. For disagreement their shared edge must be quiet, and exactly one of the two remaining edge pairs must be entirely quiet. No fitted constants enter these predictions. [Finite identities](RepairStop.lean) · [Native comparisons and exact predictions](experiment.py)

## Held spheres and controls

The full-sphere counts use manifest-pinned public comparison censuses. For the local decisions and their interfaces, we separately read the raw gateway labels, booking signs and sector words of 327,680 cells at each held depth. The windows span all twenty original faces. Requiring complete neighborhoods leaves 315,040 cells and 460,040 shared interfaces per screen. Both endpoints agreed on all tested reciprocal gateway labels and four-sign words. [Counts, denominators and sample hashes](results.json) · [Native record layout, lines 66–73](../../../../../../experiments/mamenas_visser_formation/README.md#L66-L73)

| Test | Prediction | Held level 12 | Held level 13 |
|---|---:|---:|---:|
| Marked edges, entire sphere | 46.87500% | 235,947,488 / 503,316,480 = 46.87855% | 943,740,084 / 2,013,265,920 = 46.87608% |
| Cells requesting a split | 85.00671% | 84.99365% | 84.95683% |
| Neighboring split requests disagreeing | 21.52357% | 21.56204% | 21.59834% |
| Cells requesting with one visit only | 57.81250% | 57.83202% | 57.62189% |
| Cells requesting with a gateway capable of material rotation | Depends on gate geometry | 28.06977% | 28.17642% |

A negative comparison at an antipodal port pairing can be recorded while its two generators cancel and the material clock holds. Excluding these contacts tests the effect of requiring a genuine turn. The lower fractions in the last row demonstrate the importance of specifying what observers measure. The null control gives no incompatible interfaces if every cell holds or every cell requests a split. [Native clock distinction at antipodal gateways, line 41](../../../../SPEC.md#L41) · [Control receipts](results.json)

## What forces the whole-sphere decision

In the specified four-way midpoint subdivision, splitting a triangle inserts a midpoint on every edge. Its neighbor must insert the same midpoint to remain in this conforming mesh. A chain of adjacent triangles propagates that decision through the connected sphere. The least conforming split honoring any one request therefore refines every triangle. This argument assumes the stated all-three-edge split and excludes other operators such as transition triangles. The finite theorem proves propagation from these exact premises. [Connected-mesh theorem](RepairStop.lean) · [Native adjacency and four-child recursion, lines 32–54](../../../../../../experiments/mamenas_visser_formation/geometry.py#L32-L54) · [Microphysics multiresolution prescription, lines 2396–2421](../../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L2396-L2421)

With $E_L=30\,4^L$ shared edges, the probability of stopping on a fresh sphere of depth $L$ is exactly $r^{E_L}$. All six archived spheres had at least one request, beginning with 14 marked edges among 30 at level zero. In the model, the probability of **ever stopping anywhere** is at most
$$
\sum_{L\ge0}r^{30\,4^L}\ \le\ \frac{r^{30}}{1-r^{90}}
=5.74075\times10^{-9}.
$$
This union bound holds for the declared marginal preparation at each depth without assuming independent screens. The log-base-ten probability of a halt at a freshly prepared level 202 is about $-3.405\times10^{122}$. The result is a probability calculation under the generative law. Every fixed-seed archived screen has a definite recorded outcome. [Interval calculations and six complete censuses](results.json)

Even if a future triangle reuses a gateway port, its degree is still three. A greedy cell-disjoint edge matching retains at least $E_L/5$ edges, since selecting an edge removes at most five from further consideration. Their marks remain independent. With the distinct ports checked at the root alone, the bound for ever stopping is still $r^{30}+r^{24}/(1-r^{72})<2.62\times10^{-7}$. A physically different rule for preparing successive screens could change these probabilities. [Sensitivity calculation](experiment.py)

## Does a partially filled final shell reproduce the price?

Splitting $n$ of $C$ parents would create $C+3n$ triangles. For the primary pricing branch, the continuous root lies between uniform levels 201 and 202. Matching it with partial splits at the same per-cell area would require a fraction
$$
f_*=\frac{N_{\rm price}/N_{201}-1}{3}=0.9737541332580\ldots .
$$
The predicted 0.8500671 from the four-visit criterion would give **9.46279% too little capacity** even if the mixed mesh were allowed. [Source-only price certificate](../../../../../interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json) · [Fresh interval calculation](results.json)

As a sensitivity check, let **any negative gateway comparison** request a split, including same-sector comparisons. We streamed and hash-verified the entire raw external-receipt files of both held spheres. The counts were 328,542,309 of 335,544,320 cells at level 12 and 1,314,155,350 of 1,342,177,280 at level 13. Their request fractions, 97.91324% and 97.91220%, give excess capacities of **0.41147% and 0.41068%** under the partial-shell interpretation. Every one of the forty measured original-face fractions is above $f_*$. In the raw interface samples, 3.826% and 3.792% of adjacent cells still disagree about inserting their common midpoint. A slightly closer arithmetic match therefore specifies neither an admissible whole sphere nor an exact budget. [Whole-file counts, twenty face totals and SHA-256 digests](all-receipts.json) · [Source for the streamed census](all_receipts.py)

An intrinsic horizon selector remains open. The measurements demonstrate a repeatable repair process on both sides of a shared interface. They rule out local activity under these registered preparations as a stopping criterion at 202 for the tested uniform propagation rule. A different measurable global transition or a physical discrete budget law would constitute a different test. [Previous exact price versus grid check](../intrinsic/README.md)

## Replay

From the RER repository root, run the following commands with the USB archive mounted or its path supplied in the MV_ARCHIVE environment variable. The full census reads 5.03 GB from the two raw files. Both experiments check the stored receipts by default.

~~~sh
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/repair_stopping/experiment.py
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/repair_stopping/all_receipts.py
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/repair_stopping/check_lean.py
~~~
