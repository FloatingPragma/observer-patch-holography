# How much boundary area do the four observers’ light returns allow?

**The four observers can shorten the whole boundary of a reconstructed tetrahedron at fixed volume while its face towards M gets larger.** A 96-grant work survey gives a reference shape. Moving the reconstructed directions part of the way towards the three actual incoming ports makes the sum of the four face areas fall by **0.1360%**, while the opposite face ZLR grows by **1.0219%**. Every one of 568 independent marker returns still admits the new six ranges on its own observer’s clock. Taking the incoming port centres as exact directions instead asks too much of the other observers’ clocks. [Source and detector](../../README.md) · [Independent six-length radar checks](../../ranges/work_ruler/return_ticket/either_end/README.md)

| Reading | 48-grant work ruler | 96-grant work ruler |
|---|---:|---:|
| Solid angle at M of the independently surveyed stations Z, L and R | 0.46225 sr | 0.46830 sr |
| Solid angle of the three distinct reply ports | 0.94100 sr | 0.95211 sr |
| Ratio of those angular sizes | 2.0357 | 2.0331 |
| Minimum half-angle of a single unresolved port containing all three surveyed directions, even after rotating the whole frame | 33.13° | 33.37° |
| Surveyed tetrahedral volume | 0.085273 | 0.085489 |
| Upper volume limit for the three port centres on the gate-40 control described below | 0.066689 | 0.066954 |

On writer word 00, M’s request at mark 40 receives Z, L and R at three, four and five of M’s credits on three distinct ports. On word 11 both outer responses arrive in the same receipt, six credits after launch. All 15 work prices at the receive cut stay fixed. The table uses the spherical triangle between the three measured work directions, with short great-circle edges. It measures a finite angular-size response to the writers and launch gate. Three port centres are not a continuously sampled image of an extended light source. The table supplies neither a physical weak-lensing magnification nor a position-independent angular calibration. [Gate and word controls](../README.md) · [Range and angular reader](read.py)

### A fixed-volume change that all four clocks permit

Let $C_0$ be the Gram matrix of the three **unit** directions from M to the stations and $C_1$ that of the three distinct incoming unit directions. Both come from independent purchases at the receive cut. Interpolate their angular cosines by $C_t=(1-t)C_0+tC_1$ and multiply each surveyed radial length by $f_t=(\det C_0/\det C_t)^{1/6}$. The volume is the product of the three lengths times $\sqrt{\det C_t}/6$, so it stays exactly at its surveyed value. This construction defines a proposed deformation. The source records have yet to select a value of $t$.

For **every** $t$ from 0 to 1/32, all six lengths stay inside the previously certified joint radar box. At each corner the four callers have exact dates for every event in their separate histories, including relay events. Convex interpolation gives dates for every interior set of lengths with the same marker convention and supplied caller conversions. Sixteen rational subintervals check the whole continuous deformation, at both survey doses. The original work purchases distinguish the deformed geometry from the starting shape.

At 96 grants the fractional first variation $d\log A/dt$ at zero is **−0.046185** for the whole boundary and **+0.327942** for its ZLR face. The held ruler at 48 grants gives **−0.047955** and **+0.326699**. At both doses the whole-area contraction and face expansion already occur at 1/32. A single face or the apparent solid angle can give the opposite sign to the complete area on the same fixed-volume deformation.

### Where the other clocks stop the full image

At $t=1$ the equal-volume construction requires all radii to shrink to 0.88512 of their surveyed values at 96 grants, or 0.88404 at 48. New date certificates show that **Z and M each admit all the required lengths** on all eight preparations. Both L and R exclude those lengths. The reader checks 128 full-history date assignments for Z and M and 16 exact inequalities for the two wings. [New certificates](charts.json.gz) · [Signed-ticket and date replay](radar.py)

There is a direct bound even if the three radial lengths are adjusted independently. On word 00 and the both-late controls, L sends to Z after its credit 3 and sees the particular return at credit 5. R records the same bracket on its own clock. Each terminal wait is positive. At the previously fixed conversion of 9/20 length units per caller credit of two-leg travel, both ZL and ZR must therefore be shorter than 0.9. Those two bounds also hold on early word 01. For the other two early preparations R has a wider bracket.

Let $z,l,r$ be the positive lengths of three putative rays from M. The cosines between the Z port and either wing port are below $c=0.27$ on both rulers. Each wing length $x$ must obey $z^2+x^2-2czx\le D^2$ with $D=0.9$. Its positive solutions form an interval, which therefore also contains $\sqrt{lr}$. Put $u=\sqrt{lr}/z$. The greatest possible $zlr$ is bounded by $D^3u^2/(1+u^2-2cu)^{3/2}$ at $u=(\sqrt{c^2+8}-c)/2$. Combining this bound with the measured angular determinant gives the volume ceilings in the table. At 96 grants at least one of the two wing ranges would have to exceed **0.97638** to attain the surveyed volume. This is why assigning exact point directions to the full image fails on the resolved gate-40 example even when every radius is free.

The gravity theorem requires the whole proper boundary of the same ball whose regional entropy varies at fixed proper volume. This experiment establishes a permitted whole-boundary variation, its size and a separate-clock limit on this tetrahedral work reconstruction. Which variation the physical source selects, the relationship of the tetrahedron to a proper ball, and the entropy-to-area coefficient are still open. [Finite theorem hypotheses](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) · [Einstein paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

Run `python3 -IBS read.py` and `python3 -IBS radar.py` in this directory. The second command reopens both marker archives and both sets of chart witnesses. The numerical optimizer only proposes certificates. Verification uses exact arithmetic and the Python standard library. [Scope of this follow-up](PLAN.md)
