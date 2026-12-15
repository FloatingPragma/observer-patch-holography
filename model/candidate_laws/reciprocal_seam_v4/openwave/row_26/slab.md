# How much of the sky can the two surveys sample?

**The common finite chart resolves a third direction. Around the three selected centres the available bearings cannot sample a round sky with positive weights, even if we use every reachable holder.** Nine chosen bearings still distinguish all constant, linear and quadratic angular responses on a unit sphere. This gives a way to test a local tensor prediction if the appropriate directional measurements become available.

[Calibrated projections](slab.py) · [All four components](slab.json) · [Interval and angular checks](test_slab.py) · [Origin of the third reading](port_bearing.md) · [Local comparison](local_span.md) · [Two regions at equal chart area](opposed_areas.md)

## 2a · Fixed pilots in the two surveys

Use the components reachable from observer 0 in the [deposited archives](../../../reciprocal_seam/runs/manifest.json), levels 1–4, seed 2026120113, release `20261203-electric-seams-v1`. The [record](slab.json) gives the four level manifest SHA-256 values and the archive digests. The calculation verifies the index, archive, enrolled neighbours and first receipts. It uses the spatial reconstruction team's equal-link survey. The colour comparison is a calibrated follow-up on repeated copies. A holder need not send its clocks or probes to all the other sites. The team shares direct neighbour comparisons and their agreed identifications.

Let nᵢ denote the directions whose dot products are the [signed differences of pass rates](triangle_area.md). Choose perpendicular unit axes along n₀−n₂, n₀−n₁ and n₈−n₉, called x,y,z. The axes depend only on the common port calibration. The choice of which axes to examine followed inspection of the survey. Put a²=(1+1/√5)/2 and b²=(1−1/√5)/2 with both positive. Only six ports occur at the ends of these enrolled links. In the three pilot directions the signed table gives

    port    0    1    2    3    8    10
       x    a    a   −a   −a    0     0
       y    b   −b    b   −b   −a     a
       z    0    0    0    0    b     b

For each directed comparison take half the outgoing minus incoming reading. Call the array d. Let B put −1 at departure and +1 at arrival. Each holder averages neighbour estimates with equal link weights. The equations for positions X are BᵀBX=Bᵀd with origin at 0. The component is connected, so the answer is unique in this frame.

There is also a field interpretation on the spatial team's calibration. Suppose the measured face changes span exactly the currents with Bᵀf=0, and the pilot correspondence identifies the same d. Projecting d orthogonally off those currents gives BX. Indeed d−BX has zero divergence, and every column of BX is orthogonal to every closed current. This implication requires the spanning and calibration checks. The present calculation independently uses the colour side. On each bridge the correction vanishes by summing the divergence over one side. In particular the isolated transverse increment on the Level 2 occupied path survives the reconciliation with all other sites.

## 2b · A bound that includes even the most distant outliers

Only a link from ports {0,1,2,3} to {8,10} or the reverse contributes raw height, exactly ±b/2. Denote their number by M. Reconciliation can distribute height to other links on cycles. Write D for the x span and H for the z span, taking maxima and minima over **all** participating holders.

| Level | Holders | M / links | D exceeds | H below | H/D below |
|---|---:|---:|---:|---:|---:|
| 1 | 80 | 14 / 105 | 7.61249 | .54914 | .07214 |
| 2 | 317 | 25 / 409 | 15.53271 | .48650 | .03133 |
| 3 | 1,278 | 56 / 1,671 | 32.26899 | .78141 | .02422 |
| 4 | 5,113 | 124 / 6,789 | 64.54958 | .70118 | .01087 |

The ratio is invariant under a common change of units. At Level 4 every round ball contained even in their convex hull has diameter below .70118 in these chart units. The full set spans over 64.54 along x. Changing population weights cannot enlarge the hull. The absolute height varies nonmonotonically. These are fixed pilot spans, distinct from root mean square widths along fitted principal directions. The survey measures the positions of the participating holders. Additional effective locations between or beyond them require their own construction.

**Numerical certificate.** Solve with four integer input columns, in units a/2 for x, b/2 for z and separately b/2 and a/2 for y. Round each anchored solution to an integer column g on grid S=10¹⁵ and correct once using its integer residual. For the final grid let e=g−S·solution and r=BᵀBe. Along a shortest path from 0, ‖e‖∞² ≤ h‖Be‖² with h the greatest hop count from 0. Since ‖Be‖²=eᵀr ≤ ‖e‖∞‖r_nonorigin‖₁, the grid error per entry is bounded by h‖r_nonorigin‖₁. This uses the spatial team's residual estimate. The [test](test_slab.py) encloses each coordinate with this error, including the two separate y contributions. Squaring rational bounds encloses a and b. Saved endpoint names witness the span within error. Ties are possible. Measurement errors or calibration drift in the pilots would be additional to these arithmetic enclosures.

**What might persist under refinement?** The projection gives ‖Bz‖² ≤ b²M/4. If λ is the first positive eigenvalue of BᵀB on N sites, the population RMS ratio obeys

    σ_z/σ_x ≤ b √(M/N) / (2 √λ σ_x).

For full spans use the set of holders with nonzero Bᵀd_z. Elsewhere the height is a neighbour mean, so both extrema occur on that set. If R is its largest pairwise effective resistance in the unit-weight graph, the defining energy inequality gives H² ≤ R b² M/4. This is a graph calculation. No physical resistance or force law is assumed. The condition M R = o(D²) would imply H/D → 0. The four levels do not prove it. [Gateway choices](port_bearing.md) explain why most comparisons cancel. The [local result](local_span.md) needs fewer hypotheses.

## 2b · Angular comparison at the gravity sources

Take unit bearings inferred from the chart u from each named centre to every other participant. For a round sky with normalized nonnegative weights, the mean direction vanishes and the second moment is I/3. If l ≤ u_z ≤ h, averaging (h−u_z)(u_z−l) ≥ 0 with zero mean gives ⟨u_z²⟩ ≤ −lh. The [interval check](test_slab.py) gives the following strict enclosures.

| Centre | Level | l | h | Upper bound at zero mean |
|---|---:|---:|---:|---:|
| 291 | 2 | −.340 | .001 | .000340 |
| 290 | 4 | −.378 | .016 | .006048 |
| 481 | 4 | −.915 | .018 | .016470 |

Even allowing all radii fails at each centre. On [all of Level 2](whole_sky.md) even changing the centre fails. The control at **147 on Level 4** succeeds with nine positive weights exceeding .048 each. It uses different ranges. This distinguishes placement from a universal inability to record three directions.

There is a useful alternative for a specific class of measurements. For a unit bearing (x,y,z) form the row

    1, x, y, z, x²−z², y²−z², xy, yz, zx.

For each centre the [nine receivers](test_slab.py) give an invertible matrix of such rows, certified by 160-bit ball arithmetic. Its inverse recovers the coefficients of every angular polynomial through degree two on the sphere. The first coefficient is the uniform angular mean. This includes one third of the trace for a purely quadratic response. The weights can have both signs. Absolute errors at most ε per measurement contribute less than 33ε, 26ε and 10ε to this mean at 291, 290 and 481 respectively, with the exact calibrated bearings. These bounds apply to the indicated designs. A cubic test violates each reconstruction. The design was selected using the directions alone.

For gravity, one would need a directional reading on the same effective region and clock, with a justified angular form and either a common radius or an independently established conversion. Substituting an inverse-square conversion to combine different radii would assume the radial conclusion. A reconstructed angular mean alone proves neither a physical flux through a sphere nor a coupling. These tests leave the [proper area response](opposed_areas.md), free acceleration and the propagation of light open. A theorem deriving them from measured premises need not use any such angular sampling.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.slab"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_slab"
~~~
