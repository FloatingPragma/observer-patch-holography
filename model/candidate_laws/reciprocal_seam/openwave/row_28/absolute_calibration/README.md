# Can one clock tick and one area standard describe the same triangle?

Observers 9 and 37 compared the change in their shared electric reading after one field step on the complete Level 1 sphere. A single pulse fixed the squared step to **0.1111105–0.1111115** in the prescribed face convention. That interval predicted all 26 further launches at the same detector. Six disagree with giving every face the same weight. [Counter readings](meter.json) · [Design and prior knowledge](DESIGN.md)

This gives a test of a proposed physical interpretation. Suppose the same step applies on the regular triangular chart, the chart's long waves measure the physical speed of light, and each optical triangle has the area assigned to one horizon cell. Then a comparison at the paper's pixel area would have to last **0.79231087–0.79231444 Planck times**. One Planck time fails this joint test. So does the time for light to cross the square root of the pixel area. These are conditional implications. Different physical and optical areas remain possible, and the calculation gives no independent measurement of seconds.

## Calibrating the detector between 9 and 37

Use [the deposited electric launch readings](../optical_area/readings.json) and [the geometric port lists](../carrier_ruler/charts.json) from the same complete sphere. On the seam oriented from 9 to 37 the other endpoint has the opposite outward sign. The cyclic orders trace two complete primitive corners through this edge, one through 6, 9, 37, 78 and 20 and the other through 9, 11, 10, 36, 39 and 37. All of each loop's edges are enrolled. This verifies independently that the responding faces have five and six corners, respectively, with no merger. Face 6, the pentagon, has area weight 5/6. Face 7, the hexagon, has weight 1. Those conversions and one step per comparison are [declared](../../../SPEC.md#declared-construction).

Let C be the signed seam-by-face incidence read from the launch orders. A unit loop around j with no initial magnetic field changes the reading at seam e by

$$
\Delta E_e = -h^2\sum_f C_{ef}(C^T C)_{fj}/A_f .
$$

Launch 0 overlaps the hexagon at one edge and misses the pentagon. The coefficient of $h^2$ is −1. The two owners read −111,111 divisions of one millionth from the first orientation. Half a division on each counter gives the quoted interval. The instrument resolves the declared $h=1/3$. The [other pulses](meter.json) each use a separate copy of the preparation.

| Launch | Coefficient of $h^2$ | Coefficient if all weights equal one | Change in divisions |
| --- | ---: | ---: | ---: |
| 0 | −1 | −1 | −111,111 |
| 4 | 1/5 | 0 | 22,222 |
| 5 | 6/5 | 1 | 133,333 |
| 6 | −7 | −6 | −777,778 |
| 7 | 36/5 | 7 | 800,000 |

The same reading would follow from multiplying every weight and $h^2$ by the same positive number. The corner convention breaks that degeneracy in chart units. The aperture data are computed and digitized electric responses. No elapsed Planck time enters them.

## Where the absolute scale enters

For an equilateral triangle of spacing $\Delta$, the area is $\sqrt{3}\Delta^2/4$. On the fully enrolled regular chart the [long-wavelength comparison](../../experiments/signal_race/README.md) gives $c\,t=h\sqrt{3/2}\,\Delta$ for one step in time $t$. This follows by summing the squared projections of the three independent neighbour directions, which gives $3/2$ of the squared wave number. This leading coefficient applies away from defects. Transferring it to a physical ruler is a further premise. The merged Level 1 chart supplies the local step comparison.

Write $P$ for a proper horizon cell area in Planck areas, $\tau=t/t_P$ for the duration of one record in Planck times, and $u$ for the ratio of the proper area to the optical area. With $m$ identical field steps per record, the two relations give

$$
\frac{A_{\rm opt}}{(ct)^2}=\frac{\sqrt3}{6m^2h^2},\qquad
u\,\tau^2 = m^2\frac{6h^2P}{\sqrt3}.
$$

At $m=1$ the first ratio lies in 2.598067–2.598091. The second equation gives $u\tau^2$ near 0.62776. If the [Planck clock](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) holds, the proposed proper area is about **62.78% of the optical area**. If $u=1$ instead, a Planck tick with the paper's pixel would require a step squared of 0.17699617. This would move the single-pulse reading by about 65,885 divisions. A [cell-crossing clock](../../../clocks/UNITS.md#trying-one-native-pulse-per-planck-time) with $\tau=\sqrt P$ would require $h^2=\sqrt3/6$ at $m=1$, independently of the calibration of $P$.

[Calendar.lean](Calendar.lean) checks the response interval, the elimination of the shared spacing and the exclusion for every positive integer $m$ with the same independently resolved one-step response. For $1.63096\le P\le1.63098$ the relation requires $0.6277<u\tau^2/m^2<0.6278$. At $u=1$ neither 1 nor $P$ can equal $\tau^2$. The first integer gives less than either and the next gives more than both. The registered schedule uses $m=1$. A fractional average, a different effective metric or a clock attached to a different observer operation requires separate evidence.

## An area standard independent of expansion

The [pixel map](../../../../../../code/P_derivation/README.md) gives $P=(1+\sqrt5)/2+\sqrt\pi\,\alpha$. Evaluate it three ways using the [electromagnetic reference](../../../../../../code/P_derivation/codata_2022_alpha_fixture.json) and two [certified map outputs](../../../../../../code/P_derivation/runtime/selection_accounting.json). For these comparisons there is no astronomical input to the pixel equation. The two maps assume particular running, charged content and transport. Whether this response applies to the same physical triangle remains open. The decimal constants are central evaluations. The clock exclusion above covers the whole displayed pixel band.

| Input to the pixel equation | $P$ | Conditional rate at fixed Level 202 in km/s/Mpc |
| --- | ---: | ---: |
| Laboratory inverse coupling 137.035999177 | 1.6309682094 | 55.267450 |
| Bare forward map | 1.6309720959 | 55.267384 |
| Gauge-width forward map | 1.6309682414 | 55.267450 |

The [model](../../../../../cosmology.py) uses the displayed gauge-width value. The rates in the table use the [horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), its assumed area and the imported Planck length. Replacing the pixel by the regular optical area at $m=1$, $h=1/3$ and one Planck time instead gives **43.78912 km/s/Mpc**. Neither choice has been established by these pulse readings. A common physical metric requires an explicit identification, as in the distinct [port attachment theorem](../../../../../../Lean/Screen/SeamCurrentPhysicalMetricAttachment.lean).

## Which measurement would determine the level?

On the stipulated refinement family, an independent complete survey of the shortest path between fivefold corners gives $d=2^L$. That [comparison](../carrier_ruler/README.md) works on three complete small spheres. The Level 202 survey has no such pair. A local optical calibration can be carried out without using an expansion rate. It gives no total area. Even granting a fixed total proper area, increasing $L$ by one and dividing both $P$ and $u$ by four leaves the total area and the local calibration equation unchanged with the same clock. [Finite identity](Calendar.lean) · [Numerical examples](meter.json). This ambiguity concerns the two stated equations. A complete corner survey, or independent absolute $P$ and total proper area, distinguishes those alternatives.

To test the transfer without a cosmological fit, compare a calibrated proper clock with an independently surveyed area on the same triangle. The reading of $u\tau^2$ must lie in the predicted band for the registered schedule. Then identify the full horizon of the same observer and determine its census independently. The [historical choice of Level 202](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) used distance and age data. This pulse test supplies no independent reason to choose that integer for our universe. **OW-28 stays Open.**

## Reproduce

From the repository root using Python's standard library and the project Lean environment, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.absolute_calibration
python3 -B -m "$m.meter"
python3 -B -m unittest "$m.test_meter"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/absolute_calibration/Calendar.lean)
~~~

The [reader](meter.py) verifies the manifest and archive, the primitive loops and every response at this seam. The receipt records the input hashes. Only an explicit `--create` can create a missing receipt. The [controls](test_meter.py) include a parked launch, a broken port order, a failed held prediction and synthetic pulses that would admit each calendar.
