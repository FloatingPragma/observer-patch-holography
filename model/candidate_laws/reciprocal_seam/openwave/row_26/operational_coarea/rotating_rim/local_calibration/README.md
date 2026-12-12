# Can local pulse records calibrate the missing clock rate?

At observer 22 three ways to calibrate the [rotating rim](../README.md)
from local readings still miss stationarity. A fourth, conditional
identification would pass. It requires evidence of a common optical
depth in a third spatial direction.

## Two records on each cell

The [replay](calibrate.py) reads the signed three-seam sums in
[the optical survey](../../optical_horizon/readings.json) and
[the rotations](../readings.json) of release
`20261203-electric-seams-v1`. It checks the linked receipt hash and run
manifests. The Level 2 manifest SHA-256 is
`1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.
The quadratic launches give the directional response and the
held pulse tests it. The same triangular allocation gives the optical
area $A$. A separate single-side impulse compared with an external pilot
gives wave weight $m=1$ or $2$. Neither conversion uses entropy to select
its parameters.

With every central contact open, the three areas opposite 9, 23 and 28
are $P_i=4.938106,4.213097,4.716342$. The regular pilot at 59 gives
$p=3\sqrt3$. A simple local calibration uses the area $P_i$ opposite
the contact to be closed as the area unit throughout that mask.
The other two comparisons use a kinetic normalization.

For a transverse variation $\delta E=C\phi$ on a fixed
[c2 chart](../../../../../SPEC.md), eliminate the magnetic variation
between two steps. Up to the constant mode,
$M(\phi_{r+1}-2\phi_r+\phi_{r-1})=-h^2C^\top C\phi_r$,
where $M$ has the wave weights on its diagonal. This fixes the kinetic
weights of the discrete scalar difference equation. Interpreting these
as spatially integrated scalar kinetic coefficients is an extra hypothesis.

On a static two-dimensional sheet with proper spatial metric $g$ and
lapse $N$, the optical metric is $g/N^2$. The kinetic coefficient of a
minimally coupled scalar is $\sqrt{\det g}/N$ per coordinate area. With
one lapse on each cell and common scalar normalization fixed by the
regular pilot, this gives $AN=pm$. The candidate proper area is
$AN^2=p^2m^2/A$. Either transfer the open, unit-weight calibration
$N_i=p/P_i$ to the entire mask, or recompute the lapse on each cell.

| Calibration used at 22 | Area in pilot units | Relative residual for every common price |
|---|---|---:|
| Local area unit | $A/P_i$ | >17.9% |
| Open sheet lapse carried through closure | $pA/P_i^2$ | >37.9% |
| Sheet lapse recomputed per cell | $pm^2/A$ | >4.56% |

These are lower bounds on the three comparisons together under the
[common-volume hypothesis](../PRICE.md). The exact polynomial test
includes downward rounding of each converted area by less than
$10^{-6}$. Each calibration passes for some positive price on the
symmetric control at 59.

## A conditional way through, and how to test it

For a minimally coupled scalar constant through a third direction,
let $L$ be the cell's optical depth in regular pilot depths. In three
spatial dimensions the same kinetic density integrates to
$AN^2L=pm$. If $L=1$ independently, the proper tangential area is
exactly $pm$ and [the measured entropy balance](../README.md) follows.
With unknown depth every positive lapse gives the same kinetic and
optical readings by choosing $L=pm/(AN^2)$.
[Lean checks these implications](Calibration.lean).

On the sheet or common-depth layer, a lapse shared by both cells of
a mask would require joined optical area
$D=2S$ for single area $S$, which fails on each mask. For clocks localized
separately to the two cells, the sheet predicts $N_D/N_S=2S/D$.
A common-depth scalar layer predicts its square root. With 9 closed at
22 these ratios are **1.736–1.737** and **1.317–1.318** respectively.
Two independently calibrated identical hands comparing elapsed proper
time over a common static signal interval could distinguish them.
Equal declared record counts supply no such calibration. The pulse
receipts alone establish neither a scalar layer with common normal depth
nor a fixed proper three-volume or an ordinary gravitational coupling.

Run from the RER root.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/local_calibration
python "$d/calibrate.py"
python -m pytest -q "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Calibration.lean")
~~~
