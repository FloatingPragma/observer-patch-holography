# Count both returns on one lap

**Two unmarked grants came back to two separately countable outputs on every one of the 198 circuits.** Observers 0 and 1 each received one science payment before an independent neighbour closed their local counting window. Removing one launch removed exactly one arrival. Two calibration payments to just one observer gave counts of 2 and 0. The funded contacts and the measured zeros can all be replayed. [Level 1 books](level1.json.gz) · [Level 2 books](level2.json.gz) · [Replay](replay.json)

### What the pair experiment measures

Use the [based contours](../README.md) in the forward sense, with both lanes pointing down the same guide. On fresh copies start neither launcher, register 0 alone, register 1 alone, or both together. The laboratory admits each working register along the route once and holds home 0 after its launches. This lets both receivers finish the same one-lap measurement even on an odd contour. Their later openings for work are controlled by the laboratory. The earlier freely clearing two-grant experiment independently verified both paid first-lap paths. New science payments use no ink, re-aiming or in-flight funding.

At each base register, a third neighbour receives funding for one full three-door turn and sends a closing payment on a contact distinct from the arriving science. Count the receipts from the last relay before that closing credit. A receiver with no science gets its closing payment on credit 1. One or two science hits move it to credit 2 or 3. On separate calibration copies six grants at one last relay fund two complete turns and two hits at its own outlet. This charges all six calibration grants; ordinary science inputs use at most two. [Protocol](PLAN.md) · [Acquisition](acquire.py)

| Counts at registers 0 and 1 | Even contour | Odd contour |
|---|---|---|
| No launch | (0, 0) | (0, 0) |
| Only 0 | (1, 0) | (0, 1) |
| Only 1 | (0, 1) | (1, 0) |
| Both | (1, 1) | (1, 1) |
| Both, first relay from 0 vacant | (0, 1) | (1, 0) |
| Two standard hits at 0 or at 1 | (2, 0) or (0, 2) | (2, 0) or (0, 2) |

The [reader](read.py) matches both ends of every payment on all **1,386** seven-arm exposures. On each intermediate register the pair writes exactly the science book of its corresponding single launch. At the base, the two singles account for all issues and receipts in the pair. This is a measured independence of first-lap payments on these paths.

### A false signal of antisymmetry

Take equal numbers of copies of the first even and first odd contour. Each source on its own now arrives at each output half the time. The pair is still split every time. This is an actual calibration trap for a proposed balanced mixer. On Level 1 the two chosen paths have 12 and 5 paid contacts per grant; on Level 2 they have 38 and 5. The whole ensemble consists of two known routing settings. Every outcome on it follows by routing the singles independently. Its nominal half-and-half singles therefore cannot qualify a coherent rotation. The [existing two-port exchange apparatus](../../../../../experiments/particle_identification/matter/exchange/multiplicity/README.md) has another direct control using separated arrivals.

### A one-lap determinant measurement

Two independently qualified counting bases on the **same prepared pair** would give a stronger result. Assume two occupied two-mode factors with complete number detection, a common basis and the same independently calibrated linear analyzer on both factors. Any unresolved degrees of freedom can be traced out provided these assumptions continue to hold. Exact splitting in the initial basis puts every occupied pure component in the span of $|01\rangle$ and $|10\rangle$. Write its coefficients as $x,y$. If the second analyzer's first row is $(a,b)$ with $ab\ne 0$, the amplitude for both at its first output is $ab(x+y)$. If that outcome is dark on **all** enrolled pairs, positivity forces $y=-x$ on every occupied component. The two-mode part is the singlet $S=(|01\rangle-|10\rangle)/\sqrt2$. This test requires neither prior particle statistics nor a shared optical phase at the two base detectors. [Finite algebra](Coincidence.lean)

For finite errors let $e_1,e_2$ be upper bounds on the inclusive probabilities of both particles going to the same output in each basis, allowing for missed pairs and calibration errors. Let $\theta$ be the angle between the two independently calibrated measurement axes on the qubit sphere. On the three-dimensional symmetric subspace each split projector is one line; the two unit vectors on these lines have absolute overlap $|\cos\theta|$. The sum of those line projectors has largest eigenvalue $1+|\cos\theta|$. Hence the sum of the two same-output projectors is at least $(1-|\cos\theta|)$ times the projector onto the symmetric subspace. For $|\cos\theta|<1$ the singlet weight is at least $1-(e_1+e_2)/(1-|\cos\theta|)$. Counting inefficiency that hides doubles must enter the bounds. An unresolved mixture of permutations can pass all the observations above without a second calibrated basis.

If each component experiences the **same physical two-mode operation** $U$, coherent joint transport gives $(U\otimes U)S=(\det U)S$. This holds through lane mixing as well as at the measured preserve-or-exchange settings. A qualified singlet and a coherent *pair* bypass could thus measure the determinant in **one lap on every contour**. There is no need to extract separate phases on the two returning lanes. One held control is to rotate out of the counting basis and confirm that the pair stays split. Even perfect counts allow an extra pair-only phase $e^{i\chi}$ multiplying $U\otimes U$, which would shift the inferred winding. The independently calibrated product action must include the phase relative to bypass. Two independent native payment records alone cannot fix it.

OW-01 also requires the identified physical weak block, a calibrated primitive electron unit, an independently closed gauge sweep with bounded travel, and coverage of the isolatable products. A singlet of two generic lanes does not identify an electron. [Gauge implication](../../README.md) · [Separate-lane protocol](../phase_scan/DETERMINANT.md)

Run `python3 -IBS read.py` and `python3 -IBS cards.py` here. With the candidate's NumPy environment, `python3 -IB acquire.py` reacquires all seven settings at each contour.

[Play the observer records in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-register-pair-count)
