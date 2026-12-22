# What a clock reader loses when seam order varies

At port 0 a repeated seam keeps a prepared internal polarization turning. An observer who counts the same number of visits, with the partner and orientation independently redrawn each time, eventually sees the uniform-host click probability on **every fixed polarization analyzer**. Two copies given the same sequence still return a positive SWAP sign with probability one. Thus retaining which seam acted carries information that the count alone loses. This calculation addresses the robustness of the clock reading on one allowed schedule. [Design](DESIGN.md) · [Complete outcome laws](results.json) · [Main clock study](../README.md)

One port is pure and the other eleven are uniform in the same triplet. A simulated calibration gave 3,145,728, 2,096,284 and 2,097,227 positive SWAP signs on the defect, host and cross banks respectively, each out of 3,145,728. The public squared contrast was 2,095,116 / 3,145,728. Its 99% sampling half-width for the source contrast is 0.00450. The program holds the published number fixed. The interval bounds below apply to that actual booking. The uniform host and the defect's purity stay invariant on every specified history.

| At 256 local visits | First triplet | Second triplet |
| --- | ---: | ---: |
| Return click, one ordered seam repeated | 0.129162 | 0.981573 |
| Return click, ten ordered seams drawn independently | 0.333362 | 0.342357 |
| Return click, matched radial-turn control | 0.001029 | 0.971138 |
| Uniform host | 1/3 | 1/3 |

These entries are computed probabilities. The radial control gives the same angle at every visit as the candidate, preserves the endpoint's proper rotation symmetry, and rotates about the port's own radial axis for every partner. The transverse launch then gives a return probability $\cos^2(n g)$ at visit count $n$ and turn angle $g$. It has an undamped oscillation even with the random order. The registered law's rotation axis depends on the ordered seam. Its decreasing visibility distinguishes the two rules with all ten orientations and the same moving readout controls.

## Why the loss persists beyond the sampled waits

Inside a sharp triplet, each serviced endpoint undergoes a rotation $R_e$. For independent, uniformly drawn local orders, let $A$ be the average of the ten maps $X\mapsto R_e X R_e^T$ and let $J(X)=I\mathrm{tr}(X)/3$. These maps obey $AJ=JA=J$. Outward interval arithmetic at the registered cell coordinates bounds the Frobenius norm of the nine-dimensional matrix $A^{256}-J$ by **0.011154875** and **0.352281801** in the two triplets. These numbers also bound its induced Hilbert–Schmidt norm. After $k$ blocks the bound is its $k$-th power, because $(A^{256}-J)^k=A^{256k}-J$ for $k\geq1$. Any additional visits are contractions. For a pure launch and a rank-one analyzer the deviation from 1/3 is at most $2/3$ times that bound. The conclusion also holds for every fixed effect by pairing it with the traceless deviation. An undamped fixed-analyzer clock of nonzero visibility is excluded on these unconditioned local records. [Interval calculation from the rotation formula](enclosure.py)

For copies that share a transcript, the same product of rotations acts on both. Their SWAP measurement has expectation one even after an arbitrarily long wait. Copies with independently drawn sequences have mean SWAP sign $\mathrm{tr}[(A^n\rho)^2]$, which tends to $1/3$. A receiver with the ordered seam records can condition its comparisons on them. Whether a frequency of any such observable measures the defect's rest energy requires a separate material-energy reference. [Source and native two-visit enumeration](__main__.py)

From the RER root, run `python -m model.candidate_laws.mamenas_visser.openwave.row_03.incident_order --check`.
