# Calibrating the radial reading on the same launch

Use the Mamenas–Visser 1,000-sweep level-202 archive as the preparation for the OW-28 test. The run reports 10,003,960 owners on one certified angular cut. Its 1,000 extra rings cover the reporting core's dependencies through the cutoff. The center replay reconstructs 30,000 internal sign banks, all 24,000 detector bits and 3,599.939010660 material reference visits. The six-owner continuation uses this same center's cut at sweep 130 and supplies two identifiable material receivers. The archive fixes their angular addresses and the local clock history. The deciding OW-28 reading is the independent transverse geometry of the same ingoing front at two cuts, or a source theorem that identifies the horizon from other shared records. The 274-beacon level-202 survey labelled “observer zero” uses Interval Echo and has a separate preparation and clock. [10M archive and validation](../../../../../../../docs/research/LSS202_DATA.md#1000-sweep-archive) · [Center replay and matched-area checks](../horizon_diamond_area/README.md) · [Six-owner continuation](README.md) · [Interval Echo observer zero](../../../../../../../code/cosmology/screen_coherence/README.md#observer-zeros-level-202-distanceredshift-diagram)

On the expanding de Sitter branch, the proper scale of the same angular pencil of ingoing radial null generators is proportional to its areal radius. Give the central ray and two noncollinear neighbors distinct tags. These are the minimum addresses for a two-dimensional section. At each cut, identify the same angular footprint and compare its proper area using independently calibrated transverse lengths and the surface geometry. Use a material reference clock to bound the elapsed proper time on that reconstruction. A round section and a common positive solid angle $\Omega$ give $A_i=\Omega R_i^2$. A planar triangle can calibrate the reader on a known control. Its planarity error must enter any use on a curved section. [Pencil area and elapsed-time theorems](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)

With a lower bound $S_{\min}>0$ on $R_1+R_2$ and $|A_2-A_1|\leq\delta_A$, the radius change is bounded by $\delta_R=\delta_A/(\Omega S_{\min})$. Include the clock error in a positive lower bound $T_{\min}$ on the separation of the cuts. The exact de Sitter ray equation then gives

$$
\frac{|H_\Lambda-c/R_1|}{c/R_1}\leq\frac{\delta_R}{cT_{\min}}.
$$

The bound uses $e^{H_\Lambda T}-1\geq H_\Lambda T$. It holds at any positive duration and uses no numerical expansion rate in the radius or clock calibration. If $R_1$ has an interval, also propagate that interval into $c/R_1$. Exact equality at positive proper duration puts the launch screen on the horizon. A finite-error equality constrains the vacuum rate and $\Lambda=3H_\Lambda^2/c^2$ to intervals. For example, a reader with total displacement uncertainty of one length unit and a duration of four light-crossing times of that unit bounds the fractional vacuum-rate deviation by 25% when it measures zero drift. A 1% bound at that resolution requires at least 100 light-crossing times. These examples use hypothetical physical units. The pilot's comparison appointments have no such calibration. [Integrated null law and radius bound](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L158)

## Four-station controls for the ranging instruments

The four-station straight-distance check uses all six distances and checks the three products of opposite-pair distances. In Euclidean space the largest product cannot exceed the other two added together. A positive definite Gram matrix also establishes a nondegenerate Euclidean realization for just that quartet. Each acquisition uses its own clock, route and preparation. The test distinguishes the reported four-point range assignments. A law comparison must use the held radial observable on each law's native preparation. [Exact reconstruction from receiver records](compare_rulers.py)

| Acquisition | Three opposite-pair products in its squared range units | Inferred four-point geometry |
| --- | --- | --- |
| Interval Echo, 20-cell seed 280210, selected quartet at ten emissions | 2, 4, 4 | Euclidean volume $\sqrt{11}/6$ in cubed relay units |
| Mamenas–Visser, keyed surface routes on the 20-owner board | 36, 50, 126 | No Euclidean straight-distance realization at the reported ranges |
| Mamenas–Visser, keyed surface routes on the level-202 slice | 20, 30, 90 | No Euclidean straight-distance realization at the reported ranges |
| Mamenas–Visser, supplied equal-distance control | 4, 4, 4 | Nondegenerate Euclidean tetrahedron |

In the Interval Echo survey, only 10 of the 165 source-cell quartets have positive Euclidean volume at the first cut of that seed. The repeated quartet supplies a candidate ruler to calibrate separately on a radial probe. On the Mamenas–Visser center preparation, the independent half-return ruler violates triangle inequalities at all 2,000 tested cuts. Mamenas–Visser also measures finite surface area and enclosed volume on prepared ordinary reference stocks, with a separate geometry transfer to the archived center required. The retained tags on that center provide an arrival reader under a supplied comparison schedule. Both stops have angular addresses on one carrier. Neither law's tested preparation gives a proper transverse-size and clock reading at a second radial section. [Interval Echo reciprocal echoes and tours](../../../../../interval_echo/openwave/row_28_acceleration/VOLUME.md) · [Mamenas–Visser keyed range surveys](../../../row_20/independent_rod/README.md) · [Prepared reference geometry](../../row26_stationarity/refined_geometry/README.md) · [Matched center range checks](../horizon_diamond_area/README.md) · [Retained tag receipts](README.md)

## A held comparison between the laws

Calibrate the same observable test on each law's own records. On a fixed preparation, require two angular baselines and a closing range on each of two cuts of the identified pencil. Verify the registered pulse against an independent null calibration and the two cuts against a proper clock. Include a fixed-size control, an independently changed transverse scale and a cut-route control. Keep every missed tag and refuse any radius read that uses the assigned screen radius as its target. A launch whose area changes by a resolved amount distinguishes a nonzero drift from horizon tangency on the stated branch. The sign and uncertainty of this change are the comparison between laws. If both laws independently identify the same level-202 horizon, the common de Sitter theorem gives the same vacuum rate for both. [Geometric premise and falsification](../horizon_readback/README.md#test-the-assigned-screen-with-an-ingoing-front)

From the RER root, regenerate the exact four-station comparison and check the bounds in Lean.

```sh
.venv/bin/python -B -W error -m \
  model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_front_pilot.compare_rulers
(cd Lean && lake env lean -j1 ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)
```
