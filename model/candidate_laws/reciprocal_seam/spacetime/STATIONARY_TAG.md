# Which receipts put the same excitation at rest?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

[Fixed, translated and tracking frames](RELATIVE_MOTION.md) extends this reader to clocked velocity and tests a released native stock on its authenticated guide.

At successive readings of one observer's clock, look for the same excitation tag and the same inferred displacement $x=r\hat n$ in a common nonrotating frame. The radius of an outgoing or past light cone is a separate variable from the range to the tagged source. On a locally flat inertial chart, $\hat n\cdot\dot{\hat n}=0$ for a unit bearing, so $\lVert\dot x\rVert^2=\dot r^2+r^2\lVert\dot{\hat n}\rVert^2$. Away from $r=0$, both terms must vanish for the position to be stationary. At the origin, compare the displacement vector directly. The frame, clock and source association are part of the observer's comparison.

## Two independent position-sensitive receipts

For the calibrated radial-mode reader, two signed amplitudes on the same tagged source give $b_2/b_1=2\cos(\pi r/L)$, with $0<r<L$ and $b_1>0$. An unknown common source brightness cancels from the ratio. The third readout $b_3=b_2^2/b_1-b_1$ tests the assumed source profile. For an independently calibrated radar reader the corresponding radial evidence is a stable clock-measured round trip after subtracting the measured turnaround delay. These calibrations need their own controls against changes in path and propagation speed. A single late report also admits “replied later” as an explanation. [Finite radial implications and error bounds](../../../../Lean/Geometry/RadialModeReadout.lean#L78) · [Radial instrument and timing alias](RADIAL_FIELD_EXPERIMENT.md)

For bearing, use the signed projections of the same source along three independently surveyed axes. Divide by its simultaneously acquired first radial amplitude to remove the same brightness. If the three-axis response matrix has full rank, the signed ratios determine one bearing. A fourth axis predicts an independently held response. Without the third signed axis, the example below and its mirror have identical first two projections and every radial amplitude. More repeats cannot break that exact ambiguity. [Registered source-pair observables and reflected controls](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/VOLUME_PAIR.md)

## Two-epoch test of the reader

We supplied a commissioned point-source instrument with modal and spatial responses in a ten-unit chart. Separate calibration lamps re-establish the axes at each epoch. The decoder uses only binary count receipts. It estimates range and bearing from modes one and two and angular heads one through three, then checks a withheld independent third radial mode and fourth signed head. The stimulus settings are opened only to score the predictions. The tag is supplied by the apparatus. These controls have no freely moving native stock. [Replay](stationary_tag.py) · [Raw counts and confidence intervals](stationary-tag.json)

| Change between the two acquisitions | Signed radial change, guide units | Change in bearing |
|---|---:|---:|
| Parked source, dimmer emission | −0.050 to +0.046 | 0° to 3.52° |
| Parked source, dimmer emission and detector axes rotated | −0.054 to +0.043 | 0° to 3.53° |
| Source moved outward | +0.862 to +0.934 | 0° to 3.17° |
| Source reflected to a different bearing at the same range | −0.030 to +0.047 | 61.10° to 66.81° |

Both held detector comparisons pass in all eight acquisitions. The intervals separate the two deliberately introduced changes. The parked controls bound motion between the measured epochs, at this precision. The experiment does not establish a continuous trajectory between them. A stationary centroid can also contain opposite momenta. The rest-energy application needs the independently calibrated recoil and the same excitation on a matched physical vacuum.

## Independent repeat from two origins

We repeated the acquisitions with a new random seed and independent reference-lamp counts. A separate decoder bisects the radial response and reconstructs the angular intensity vector from the reciprocal basis of the surveyed axes. It holds out the third radial response and fourth angular detector. Those checks pass for all sixteen acquisitions.

In each of eight paired epochs we first fit the position using observer A's receipts. A survey of the relative origin $b$ and shared spatial orientation $R$ gives the prediction $x_B=R(x_A-b)$ for observer B's reconstructed displacement. This is a spatial comparison of matched acquisition epochs, with the baseline and orientation supplied. B's entire target acquisition is withheld from this position prediction. All eight independent B fits agree within the joint uncertainty. The largest difference is 0.0125 guide units. Before fitting B's position, we also predicted its second radial mode and four signed directional readings, each normalized by its first radial mode. B's lamp calibrations supply the response axes. All forty withheld target ratios agree within uncertainty.

The repeat also moved B while the source stayed parked relative to A. A's range change is between −0.033 and +0.036 guide units and its bearing change is below 2.38°. B reads an increase of 0.037 to 0.117 guide units and a bearing change of 38.0° to 42.6°. In the reflected-source control, a change that is purely angular for A changes both range and bearing for B. These are observer-relative positions reconstructed from calibrated instrument readings. The supplied source and survey still need a native counterpart. [Independent decoder](stationary_tag_repeat.py) · [Fresh receipts and withheld comparisons](stationary-tag-repeat.json)

## Does the native stock carry those receipts?

The scoped Level 202 audit replays 58 clocked source bookings and their signed material measurements. The second endpoint can hold a copied detector result. **Zero** bookings give a second material endpoint with a clock reading for arrival. The record establishes who held and compared a stock result. It does not yet supply repeated range and bearing readings for a tagged excitation. The stationary-tag test identifies the missing comparison on that archive scope. It requires fresh target-sensitive acquisitions, with a retained partner to distinguish the launched stock from a matched background, forwarded to the same observing frame at multiple clocked events. [Native audit and the three-station example](material-fronts.json) · [Existing guided and released energy readings](../particles/standard_model/REST_ENERGY_RELEASE.md)

Replay from the RER root.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.stationary_tag --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.stationary_tag_repeat --verify
```
