# A neutral correlation predicts a change of path volume

**Holders 3 and 4 can predict which way four volume readings will move from two exchange signs.** Opposite preparations have equal entropy and all their instantaneous neutral stress profiles agree. A charged visitor still distinguishes them on a fixed chart. The experiment measures where a probe goes. Identifying a change of the chart itself requires another comparison.

[Calculation](path_volume.py) · [Results](path_volume.json) · [Tests](test_path_volume.py) · [Interval check](test_path_precision.py) · [What changes when a stop is omitted](path_memory.md)

## 2a · One line and two instruments

Use entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. [Registration](probe_guide.py) supplies the names, ports and priorities. These are simulated follow-ups with supplied repeat preparations and sharp detectors.

| Site | 1 | 2 | 3 | 4 | 5 | 6 | X |
|---|---:|---:|---:|---:|---:|---:|---:|
| Holder | 1370901816 | 1370901768 | 1370899716 | 1370899719 | 1370899718 | 1370899724 | 1370899760 |

1. **Neutral copies.** In the 20 words with three upper letters let U complement every letter. Use (I+tU)/20, −1 ≤ t ≤ 1. Compare exchange signs on 34 at release and after B,A,B, with B=(23,45) and A=(12,34,56). Keep the first result, preserve coherence inside each answer and pool all branches. Each holder counts continuing writes including waits.
2. **Visitor copies.** Start afresh from the same preparation. At X attach one colour carrying one third, with [balanced fixed exterior](../row_27/visitor_balance.md) and zero active fields. Repeat (45,3X), (56,23), (34,12). After 57, 60, 63, 66 and 69 writes match the seven position reports. Each sharp position leaves twenty neutral alternatives coherent. Record all five positions on one copy. Read any earlier signs or letters on separate copies.

### Why the signs work

U commutes with every neutral swap. Its contribution to any instantaneous proper subset of letters vanishes because the discarded letters differ in each complementary pair. Thus on unprobed neutral copies every such marginal agrees at every appointment, including the [site exchange, current and pressure](../row_23/neutral_stress.md). For t = ±1 both spectra have ten equal positive weights, with [entropy ln 10](bit_range.md).

With a and b the even or odd projectors on 34 and T=BAB, the two-sign effect is a T† b T a. In order even-even, even-odd, odd-even, odd-odd the exact probabilities are

    (327,121,121,71)/640 + 3t(1,−1,−1,1)/320.

Agreement has probability (199+6t)/320. This determines t on this family. An absolute error ε in that rate allows 160ε/3 on t. A single sign gives no information about t.

## 2b · What the positions predict

Use the [matched electric slots](../row_27/spoke_projection.md) (3,1,10) and (0,2,8). On this seven-holder tree the forward colour turns use the basis (3,1,11) and its antipodes (0,2,8). [Slot reversal and colour reversal](survey_marks.md) require separate checks on extended trees. The Gram matrix G has diagonal one and off-diagonal −1/√5. The physical interpretation of this choice remains open. For positions xᵢ in this basis, form five rows (1,xᵢ) and let dᵢ be the signed four-row minor omitting row i, numbered from zero. The positive minors triangulate the hull. Equivalently, take one tetrahedron and add the tetrahedra on its visible faces from the fifth point. Repeated points are allowed.

* Spatial hull volume is √det(G) times Σ max(dᵢ,0)/6.
* The absolute four-simplex volume in continuing-write units is √det(G) times |Σ i dᵢ|/8, by expansion in the count column. All time offsets cancel and the spacing is three. No conversion to proper seconds is assumed.

Any common invertible linear spatial recalibration preserves both nonzero tests and multiplies the means by the same positive factor. Projecting into the field plane collapses both volumes.

| t | Sign agreement | Spatial nonzero | Mean hull | Four-simplex nonzero | Mean four-simplex |
|---:|---:|---:|---:|---:|---:|
| −1 | .603125 | .193089 | .018321 | .186410 | .017658 |
| 0 | .621875 | .191347 | .018142 | .184851 | .017563 |
| +1 | .640625 | .189605 | .017963 | .183293 | .017467 |

All four means or probabilities are affine in t by the measurement rule. Use half the endpoint difference times the error in t for propagated error, plus the detector and chart errors. As a separate replay control, the two [opposite current orientations](../row_23/neutral_stress.md) give spatial rates .201670 and .188688 and spacetime rates .195548 and .182009. These are ensemble probabilities, without counting noise.

## A moving control for both volumes

Use [D and Z](layer_aperture.md) at neutral appointments 0 and 2. Let W = Z₂+D₂−D₀+U. At release of the visitor the two tables I/20 ± W/160 agree on the entire word histogram, the exterior 1256, all single exchange signs and all three profiles. They are positive since ‖W‖ ≤ 2+2√2. Later neutral profiles can differ. This control was selected after examining the detector.

Of 16,807 possible position words, 1,351 are reachable. Ten joint pairs of volume bins occur. The plus preparation loses probability on every occupied bin other than (0,0), with each loss above .00000716 by [interval arithmetic](test_path_precision.py). The gain at (0,0) is .00093386. Thus the mean of **every** coordinatewise nondecreasing score nonconstant on this support falls. Subtract its value at (0,0) to see why. Normalizing its range to one gives a minimum gap above .00000716. A comparison of two estimated scores needs individual errors below half this bound for a uniform sign test.

A separate [one-stop comparison](first_charge.md) bounds the neutral exchange. The [first-position theorem](path_memory.md) explains the dependence and gives a different comparison on the same guide. Neither a volume spanned by successive detections nor its sensitivity to neutral correlations establishes area variation at fixed proper volume.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.path_volume` from RER.
