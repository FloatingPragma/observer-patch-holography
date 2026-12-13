# Can three shared directions tell a shell from a horizon?

[All twenty triangles](../record_ball/recovery/ports/cover/README.md) give a winding test directly from the same reporting core.

[Three full returns](../record_ball/recovery/ports/turn/README.md) also exclude the proposed transport on three positive disjoint regions with curved boundaries on a round sphere. The gateway labels tolerate every positive shell lapse through one.

A [travelling gyroscope](../gyro/README.md) could supply an independent comparison on a supported sphere. Two speeds suffice. The Level 202 two-colour transport fails the full family of delayed laps even allowing unrecorded whole turns.

**A calibrated spatial comparison can.** Three observers seen from the
centre at known openings, together with their three directions from a
fourth observer on the same round shell, can determine its static lapse
geometrically. A single survey of the shell's proper area would then
give the horizon area. The following test checks the proposed use of
the three gateway addresses for the directions.

On the **Level 202** material comparison, the three responses really span
three dimensions. At a horizon the corresponding spatial geodesic
directions would span at most two. Projecting the addresses onto a plane
gives exactly 120° between each pair in the calibrated frame. Using those
as literal surface bearings leaves zero area inside each of three
candidate geodesic hexagons. The measured chart also preserves the
proposed normal while reversing the forward tangent of travel. These
tests exclude particular interpretations of the comparator. The physical
identification of a horizon from an effective reconstruction remains open.

[Design and prior knowledge](DESIGN.md) · [Counts and tests](readings.json) ·
[Local records](stations.json) · [Algebra checked in Lean](Normal.lean)

## From bearings to the measured quantity

Use the [static vacuum branch](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L216-L243)
and the [same centre and shell](../static_cap/README.md) throughout.
Suppose the centre sees a shell station and three peers at pairwise
openings θᵢ from that station, 0 < θᵢ < π. The station measures unit
directions uᵢ to those peers **along shortest spatial geodesics** on a
static slice. These are spatial survey directions. A light ray in the
optical metric needs its own conversion. No global microscopic time is
used. Agreement on the survey in this effective static frame is a
hypothesis.

Divide lengths by horizon radius R. The spatial metric
dr²/(1−r²/R²) + r² dΩ² becomes a unit three-sphere after rescaling,
with points P = (sω,q), s = r/R, q = √(1−s²). The outward radial unit
direction is N = (qω,−s). A peer P′ has ω·ω′ = cos θ. The initial
direction toward it is proportional to P′ − (P·P′)P, with inward
component qs(1−cos θ) and shell tangent length s sin θ. Consequently

    tan γᵢ = q tan(θᵢ/2)
    dᵢ = −uᵢ·N = sin γᵢ

where γᵢ measures pitch below the tangent plane. At the equator q = 0
all three directions are tangent. This is a spatial limit. No stationary
clock at the horizon is presumed.

For independent uᵢ with Gram matrix G, write −N in this basis. Its
coefficients are G⁻¹d, so its unit norm requires

    d(q)ᵀ G⁻¹ d(q) = 1.
    A_H = A_shell/(1−q²)               Λ = 12π/A_H

The second line follows on this branch by
[the shell theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L96-L135)
for a separately measured proper shell area. For either registered
triple G = (1+c)I − c11ᵀ with c = 1/√5 and 1 the all-ones column.
G⁻¹ = (I + c11ᵀ/(1−2c))/(1+c) is entrywise positive. Every dᵢ
increases strictly, so the first equation has at most one q on [0,1].
It has a solution if the left side reaches one at q = 1 or earlier.
Equality first at one is the flat limit. The equation determines the
local normal and q up to frame convention. Further global survey
comparisons could still fail.

For **any** unit normal, Σᵢ(uᵢ·N)² ≥ 1−2c by the least eigenvalue.
At least one pitch has magnitude ≥ 10.8123°, hence at least one
opening must be ≥ 21.6246° for this chord interpretation even in the
flat limit. For equal openings the common d² is (1−2c)/3.
[Tests](test_measure.py) construct actual chords of a unit three-sphere.
Openings of π/2 and q = 0.1909830056… reproduce G and recover that q.
Openings of 0.1 radians are incompatible. Unequal openings recover a
different planted q. **These openings are controls.** The release
provides no such independent survey. [Normal.lean](Normal.lean) checks
independence, the scalar normal equation, equal pitch and the final
zero-area arithmetic. The embedding, monotonicity and geometric
hypotheses are given here.

## Which comparisons were made

Use [20261203-electric-seams-v1](../../../RUNS.md#local-data-and-collider),
level202-r7904 manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The aperture centre is observer 0 (key 1597151118). Fourteen stations
on the three [previously surveyed rings](../central_capacity/readings.json)
record enrolled contacts in both directions around each ring. The
slot-zero neighbour 1597151106 booked a held comparison with 1597151107.
The actual row gives chart 30 and mouth 2 → 1, trial 1 and blade 17,
raw plus and corrected minus. This one shot identifies an operation.
The precision below comes from matched comparisons pooled by the
analyst across the reporting core, with common calibrations. Observer 0
is never assumed to hold that pool. These are [terminal comparisons](../../../coupled/coupled_run.cpp#L216-L250)
on fresh cohorts, with no time interval inferred from a data offset.

The [count archive](../../../runs/level202-r7904/signed-detector-summary.json)
contains 1,838,235 signed held trials on chart 30 and 574,180 on 31.
Each trial supplies two arms. Compare each panel separately to all
120 registered charts on its actual setting counts. Use the
[traced electric reader](../../../coupled/ELECTRIC_READERS.md#exact-chart-and-flux-calculation)
with blades 22 and 23 at half probability. Raw counts retain only
the indicated chart for each panel. Corrected counts retain 30 and
31 for each. Their 12-port permutations coincide and are self-inverse.
The erased blades alone retain all 120, and a planted identity on the
same setting census recovers both identity representatives.

A direct rank test uses just three corrected blade contrasts, without
assuming the target angles. For each signed port pulse take the plus
frequency on the positive pulse minus that on the inverse. Select
blades (13,7,5) and reverse the sign of the second column. The three
coordinates are precisely the imaginary off-diagonal colour probes.
In the [registered pulse](../../../coupled/joint_structure.py#L54-L120)
the colour projector is (I−vvᵀ−i[v]×)/2 for the transported unit
address v. Its phase is ±π/6, with opposite phase on the weak
projector. The resulting trace is 3+√3. Taking
Im(conj(Tr U) Tr(BU))/25 in the plus probability and differencing the
two phases gives (3+√3)v/25 on those signed blades. The code checks
all twelve predictions against both calibrated tables. The corrected
maps agree, so we pool each setting across the two panels. The two
actual port triples are fixed by the local station records.

| Addresses | Smallest singular value of the observed contrast | Effective count n | Lower bound on nσ² |
| --- | ---: | ---: | ---: |
| 0,2,8 | (0.083553, 0.083554] | 8200 | 57 |
| 1,3,10 | (0.058185, 0.058186] | 8224 | 27 |
| 0,3,4 (antipodal control) | (0.003517, 0.003518] | 8225 | 0 |

Thus even a common linear distortion of a planar three-direction
signal is insufficient under the stated conditional count model.
Allowing different unknown maps across stations or a nonlinear
readout changes this test. The count result tests dimension. Exact
angles below use the [calibrated frame](../../../../../../model/experiments/joined_seam/current_epoch.py#L33-L72).

## Two consistency checks on the tangent interpretation

1. The signed sum of the three addresses picks a normal axis. Remove
   the component along that sum. With P = I−11ᵀ/3 the projected Gram is
   PGP = (1+c)P, giving normalized pair cosines −1/2. A simple convex
   spherical hexagon joining successive neighbours by short great-circle
   arcs then has six 120° interior angles. Its spherical excess is
   6(2π/3)−4π = 0, so it encloses zero area. All three surveyed rings
   have this problem. A positive control with six equally spaced
   vertices at colatitude arccos(1/√3) has interior angle 2 arctan 3
   and positive area. The zero is an exact consequence of using the
   registered projected bearings. No claim is made that finite counts
   resolve tiny deviations from those angles.
2. Suppose the signed sum really points radially, and the chart carries
   a parallel vector along a great circle **of the shell**, with central
   angle θ. In the ambient spatial slice the normal N and unit forward
   tangent T = (ω′,0) satisfy ∇θ N = qT and ∇θ T = −qN, by projecting
   their derivatives into the three-sphere. Thus parallel transport
   sends N to cos(qθ)N − sin(qθ)T at the peer and T to
   sin(qθ)N + cos(qθ)T. The chart sends the whole triple to the peer's
   triple and preserves its sum. This alone would imply q = 0 for
   0 < θ < π. But it sends the projected outgoing address to the
   peer's outgoing address back to the source. That is −T at the
   peer, contradicting the same transport at q = 0. A separate
   half-turn around the normal could fix one link. It would need
   independent physical justification, and the hexagon test would
   remain for the specified bearings.

The [screen construction](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L2709-L2733)
distinguishes the local Gram from the supplied cross-carrier convention.
The [physical metric attachment](../../../../../../Lean/Screen/SeamCurrentPhysicalMetricAttachment.lean#L14-L42)
likewise calls for a joint physical ruler. Other reconstructions,
curved paths, coarse directions and inner shells remain possible.
The needed comparison is a qualified spatial survey on the same
observer branch with a calibrated area. None of the above turns
chart words into lengths or the aperture centre into a demonstrated
static centre.

## Error accounting and replay

Use independent conditional Born draws given the bookings and settings in
each arm. This is a sampling model for the simulator, with a fixed seed in
the archive. The following bounds concern these specified tests on that
model. They do not cover selection among other exploratory readings or
systematic errors in physical calibration.

For chart i round its table probabilities to h/D, D = 100000.
In each bin with k plus out of m, let w be the difference of rounded
numerators for a competitor and i. Under i the sum
T = Σ[w(Dk−mh)−m|w|] has nonpositive mean even allowing a full
rounding unit. Hoeffding's upper exponent is 2 max(T,0)²/(D² Σmw²).
Use the least squared error competitor, retain i if the exponent is
below 13 or the contrast vanishes. Union over 120 possible competitors
for the true chart in each of four panels costs at most 480 exp(−13).
The smallest excluded integer exponent is 79. This is a comparison
within the registered family.

For the measured 3×3 matrix M let n be the least floor of
4m₊m₋/(m₊+m₋) over its nine signed pairs. Bracket σ with exact
rational leading minors of MᵀM−σ²I. Under a rank-two or lower mean,
fix a unit right null vector v of the mean. Each component of Mv is
centred with sub-Gaussian variance proxy ≤ 1/n by Hoeffding, and
the rows use disjoint draws. For a fresh standard normal three-vector Z,

    E exp(n ‖Mv‖²/3) = E exp(√(2n/3) Z·Mv)
                      ≤ E exp(‖Z‖²/3) = 3^(3/2).

Since ‖Mv‖ ≥ σ, nσ² ≥ 27 has probability ≤ 3^(3/2) exp(−9)
under this null. Together the two specified triples and chart tests
cost less than 0.00237 by a union bound. Neither arm independence nor
independence of chart and rank decisions enters that sum.

From the repository root in the research environment run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.normal_transport
d=model/candidate_laws/reciprocal_seam/openwave/row_28/normal_transport
python3 -B -m "$m.measure" --verify
python3 -B -m unittest "$m.test_measure"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Normal.lean")
~~~

The replay uses the checked-in counts, hash-linked to the raw material
rows, and a bounded extract of fourteen local records. With the
archive mounted, check the latter by running

~~~sh
python3 -B "$d/stations.py" "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904/material"
~~~

The extract check reads selected rows and verifies file sizes. It does
not hash the full mounted arrays. The extraction option is `--extract`.
