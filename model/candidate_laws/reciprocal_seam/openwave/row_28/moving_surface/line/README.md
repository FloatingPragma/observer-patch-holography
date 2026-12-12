# Four stations can replace the area survey with one length

On the [two-motion branch](../PAIR.md), four stations at equal proper
spacing d on one shortest spatial geodesic can determine Λd². Each station
can have its own unknown gain. On the Level 202 electric comparison the
first usable response gives the flat limit. Nine later responses pass the
geometric range test, with different implied curvatures. This instrument
has no identified delay at which its two responses are the required
normal motions.

[Exact records](record.json) · [Measurement](read.py) · [Independent recurrence and controls](test_line.py)

## Why the gains cancel

Require the full shape-preservation and time-symmetric vacuum hypotheses
of the [proof](../PAIR.md#what-observers-have-to-establish). Then K=Λ/3
is positive and constant, and each normal motion h obeys Hess h = −K h g
on the surface with metric g. Along the unit-speed geodesic, h″=−K h.

Write vᵢ for the two matched responses at station i, in path order
0 to 3. Set Dᵢⱼ=det(vᵢ,vⱼ). With α=d√K, each row has form

    vᵢ = gainᵢ (cos(iα), sin(iα)) B

for one common two-by-two matrix B of initial data, including any fixed
mixing of the two settings. Thus Dᵢⱼ is gainᵢ gainⱼ det(B) sin((j−i)α).
If D₀₁D₂₃ is nonzero, all four gains and the basis cancel in

    X = D₀₂D₁₃/(D₀₁D₂₃) = 4 cos²α.

Require a direct arc shorter than a semicircle, 0 < 3α < π. The full
allowed interval is 1 < X < 4, with unique Λd² = 3 acos²(√X/2).
The endpoints require separate interpretations. An independent proper
length d sets the physical scale. Arbitrary station gains would still
need calibration for a separate test of the Hessian equation.

## What the four record

Use the [R, B, A, L ports](../../lapse_line/README.md) in that order.
B is observer 0, address 1597151118. The original calls give adjacent
first responses one record apart and skip-one responses two apart.
Equal prompt optical distances and equal proper distances in the
specified spatial slice are **separate hypotheses**. The port timing
alone establishes neither.

On the [three intact hexagons](../../central_capacity/README.md), wind
one balanced stock on the right or on the left, restoring all stocks.
Each station subtracts its parked electric reading on the indicated
seam. The same delay applies across stations and settings under the
declared continuing record clock. These are simulated follow-ups on the
common surveyed wiring of both cuts of release 20261203-electric-seams-v1.
The receipt binds the two manifest hashes and the port survey. This is
a separate aperture from the [joined-face test](../README.md).

Keep every delay 0 through 23 from the exploratory comparison. At
release the denominator vanishes. After one free comparison the rows are
(1,0), (2/3,−1/3), (1/3,−2/3), (0,−1), giving X=4. The next reading
gives 3364/225, outside the range. Delays 9, 10, 11, 13, 14, 15, 16,
18 and 20 lie inside it. The first three imply Λd² of 2.88858,
0.18247 and 0.62740 respectively. A common geometry cannot explain
them all by changing gains or launch basis. Timing selects none of them.
The tests replay all 192 signed differences by a distinct recurrence,
reverse one winding and recover X=9/4 on a constructed round arc even
after changing all four gains and mixing the two motions.

## Resolution

For sensitivity only take d=ℓP and the [conditional Level 202 amplitude](../../static_cap/README.md).
Then α²=4π/(20·4²⁰² P★), with P★=1.6309682414.
Using 333/106 < π < 355/113 and α−α³/6 < sin α < α gives
3.729×10⁻¹²² < 4−X < 3.730×10⁻¹²². Every interior sample has X<3.77.
At the first comparison changing only B's first entry by δ changes X
by exactly 6δ. A change below 6.22×10⁻¹²³ suffices to match the target
in that ratio. A counter at 10⁻⁸ divisions cannot resolve this difference.
No Planck spacing or physical displacement is inferred from these data.

From the repository root with SymPy and pytest available, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.line.read
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface/line
~~~
