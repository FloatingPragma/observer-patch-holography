# Can two measured clocks predict where a third station sees light?

On the specified static isotropic fluid branch, the answer is yes. Two supported clocks fix the optical metric once the spatial survey is supplied. For the three named Level 202 stations, every member of the tested positive-density, nonnegative-pressure family satisfying the dominant energy condition gives a held-to-near radar-range ratio between **0.863891 and 0.863899**. The native apparatus gives **1** with two different transmitters. One transmitter preserves the measured eight-unit source contrast through emission, reception, reply and return. Identifying these exact registered ranges with the fluid geometry’s first light flights at the version-zero positions fails. The finite clock does not resolve travel within an appointment. [Measured records and predictions](readings.json) · [Replay](measure.py)

## Derive the held reading

Use the [98-event source chart and static perfect-fluid calculation](../../row_26/shell_mass/observer_metric/README.md). The sender is 1597173349, the first receiver is 1597173354, and the held receiver is 1597173357. The chart assigns their positions at local version zero. With radius parameter R = 114, let u = |x|²/R², taking x relative to the chart centre. Positive spatial curvature gives the length factor C/(1+ku). Hydrostatic isotropy gives the lapse N = 1+β(1−q), with q = (1−ku)/(1+ku), normalized at the centre. Thus N = (1+λu)/(1+ku), with λ = (1+2β)k. A static light ray measures optical length C|dx|/(1+λu). An overall normalization of N cancels from proper radar lengths.

If the near clock reads Rₙ times the sender’s elapsed interval between two matched crests, put t = Rₙ(1+kuₙ)/(1+kuₛ). Then λ = (t−1)/(uₙ−tuₛ), provided the denominator is nonzero. At the centre p/ρ = (2β−1)/3, so 0 ≤ p ≤ ρ requires 1/2 ≤ β ≤ 2. The allowed near-clock ratios lie within [1.00000004365, 1.00000017464]. The commissioned reference clock panel admits this range. Four 25 ppm altered-gain controls each exclude it. The measured counting precision leaves multiple fluid solutions. [Clock counts and gain controls](../../row_26/paired_clock_chart/receipt.json) · [Algebraic implications](OpticalTriangle.lean)

For positive λ the optical spatial metric is a stereographic round metric. Write c = λ/R². Its direct flight length between x and y follows from the ordinary sphere chord formula,

$$
d(x,y)=\frac C{\sqrt c}\arcsin\!\left(\frac{\sqrt c\,|x-y|}{\sqrt{(1+c|x|^2)(1+c|y|^2)}}\right).
$$

The short geodesic stays in the spherical cap, which is smaller than a hemisphere. The shortest route cannot profit from leaving the assigned ball on the [specified bounded exterior continuation](../../row_26/shell_mass/observer_metric/README.md). The chart segment stays a Euclidean distance at least R − max(|x|,|y|) from the boundary. Any detour there has Euclidean length at least the square root of the squared chord plus four times the squared clearance. The replay checks that this exceeds even the maximum allowed optical speed-up. The allowed optical conformal factors lie between C divided by (1+4k)(1+16k/(1+4k)) and C. Applying both extremes to both chord lengths gives the family-wide conservative bound above.

The sender’s proper round trip is 2Nₛd(x,y), and this common prefactor cancels in the ratio. Differentiating d with respect to x gives a tangent towards y proportional to (1+c|x|²)(y−x)+c|y−x|²x. The conformal metric preserves the angle between these tangents. Thus the same near clock and spatial survey predict both the held range and the separation between two bearings, without fitting a time or angle from the held receiver.

| Static example | Sender’s near and held round trips, chart units | Held / near | Angle between the two rays |
|---|---|---:|---:|
| β = 1 | 256.460211 and 221.554645 | 0.863894811 | 0.906049712 rad |
| β = 3/2 | 256.460215 and 221.554656 | 0.863894838 | 0.906049816 rad |

## What happens on the weighed source?

The [closed source intervention](../../row_26/guard_reconstruction/joint-exterior.json) changes the complete recorded energy by +8 exchange units. The calculation retains four birth orientations, their sixteen signed native branches each, and both source settings. Initially the held receiver’s local exchange gives zero electric current on all 64 matched branches. Seven reversible exchanges put charged references at the three heads. This installation costs **−3 in both source settings**. It preserves the difference of eight while changing both absolute preparations. Neither equal installation work nor equal subsequent energy differences establish a common local stress tensor, lapse or geometry. The source chart’s independently described area intervention and this eight-unit guard preparation also have different physical definitions.

Use a freely evolving six-edge electric reference mode on a matched clock copy. On the sender’s own seam two consecutive flux readings distinguish seven successive phase landmarks. Both remote stations compare their private seams on the marked and sham copies. A conditional reply occurs on the first observed difference. All 29 complete enrolled faces in the sampled aperture take the free native field step. A protected clock copy and the interleaving of field reads, material writes and returns are parts of the instrument.

| Source and reader | Near return | Held return | Source-energy difference |
|---|---:|---:|---|
| Single-seam charged exchanges | 4 sender landmarks | 4 sender landmarks | +8 before the launch, **31/4** immediately afterwards |
| Hold the far charged reply for one more landmark | — | 5 sender landmarks | Changed turnaround |
| Wind and unwind the pilot stocks | 3 sender landmarks | 3 sender landmarks | **+8** at the completed launch, at first receipt, after either completed reply and at the return, on the tested orientation |

The initial marked sender and the two local receiver taps use geographically disjoint seam pairs. The local charged exchange moves matter and changes the source contrast by 1/4. Reversing the *names* of its two endpoints executes the same swap. Strictly changing just one seam’s flux while preserving its endpoint charges is incompatible with the finite Gauss balance.

A 12-seam enrolled circuit through the sender avoids both remote owners and both receiving seams. A tour, a swap to a side reference, the reverse tour and the second reference swap use 26 exchanges. Testing both orientations on every prepared state restores each stock, collar and amplitude and leaves only an oriented unit circulation. The write consumes energy: depending on orientation and preparation the increment is 3/2, 5/2, 19/2 or 21/2. Each increment is the same in the two matched source arms. The near and held private responses at the second curl update are +1/81 and −1/81 per unit winding. Reversing the winding reverses both signs. Averaging away the polarity is unnecessary.

Two separate response circuits also restore their stocks. The near circuit has ten edges, the far circuit six. Both avoid the sender’s sensing seam. The far circuit passes through the near owner. One subsequent curl update brings −2/9 or +1/9 to the sender per respective oriented unit return. The meter is recomputed on the evolved sharp-field branches at the reception, reply and return. It keeps face magnetic labels in comparing material branches; the paired magnetic-field distributions agree in the two source settings. The claim concerns the energy *difference* at the stated checkpoints. Matching these distributed windings to point emission, point reflection and null propagation remains a separate premise. Individual operations inside each winding consume preparation steps whose physical proper durations this protocol does not measure.

## What did the timing and bearing controls rule out?

A common conversion of registered sender intervals into the static chart’s prompt ranges gives an exact contradiction, under the joint assumptions of stationary version-zero sites, those proper-clock readings and prompt null responses. An unknown timing error in each complete arm changes that conclusion. If both observed intervals equal T while each physical duration may differ independently by up to δ, the smallest permitted ratio is (T−δ)/(T+δ). Compatibility with any ratio at most q therefore requires δ ≥ T(1−q)/(1+q). For T = 4 the necessary lower bound is 0.29208 landmarks. Independent errors of opposite signs can reach the conservative envelope’s upper endpoint at that value. The finite detector has no certified smaller bound for a hypothetical continuous travel time. The extended winding arms have their own timing and support uncertainties. [Error-bound proof](OpticalTriangle.lean)

All three sender ports were read. On the intact aperture the near and held first reply vectors per unit current are (1,0,−1)/81 and its negative. With unknown signed reply amplitude those directions are indistinguishable. This degeneracy persists at every appointment on the fixed linear 29-face circuit: if D is oriented seam-by-face incidence and H is its three-row sender restriction, the replay checks that H(DᵀD)ʲDᵀ(eₙ+eₕ)=0 for j = 0,…,28. Cayley–Hamilton gives every higher moment, hence every later signed response. An independently verified shutter commissions the missing 1597173350–1597173356 seam and its face. Separately triggered near and held return heads now have linearly independent first vectors, (0,1,−1)/81 and (−1,1,0)/9. The aperture distinguishes two signals there; converting their measured components to an angle in radians and tying that calibration to the same source is still required. [Earlier independent shutter survey](../optical_transfer/FACE_PROBE.md)

OW-27 retains a physical premise. A repeatable native mark can be transmitted and answered without altering the measured source-energy difference at those checkpoints. The records do not select a physical proper-null delay or a calibrated bearing. The chart’s two-clock theorem would credit those downstream effects once its spatial, clock, source and propagation assumptions are independently met on the same preparation.

From the research checkout run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_optical_triangle.measure
cd Lean
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_27/source_optical_triangle/OpticalTriangle.lean
```

Add `--archive` to repeat the material comparison on both mounted release cuts. The source, gate sequence, field traces, timing and control data are recorded in [the receipt](readings.json).
