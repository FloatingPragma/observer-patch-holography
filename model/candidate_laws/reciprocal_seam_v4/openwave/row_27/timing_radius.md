# Does one receiver's first-hit record trace free motion?

**Every one of nine launch families has an interior radial maximum on both readers.** This rules out tracking the aggregate mark as one freely falling body in a static de Sitter patch centred on the specified comparison, even with arbitrary increasing clock assignments. A changing internal mixture on a fixed path can produce the signal.

[Local frequencies and bounds](timing_radius.json) · [Reader](timing_radius.py) · [Controls](test_timing_radius.py)

## 2a · Two local frequencies suffice

Use the Level 202 radius 3,000 enrolment, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The carrier team's first-signal tapes are simulated v4 follow-ups. The receipt retains all seven answers at each end for self comparisons and pins both source tapes and their metadata. It requires no colour answer, joint time or launch-success flag.

On two independent seven-holder arms, repeat the same preparation family at source writes 3, 7, 11, 15, 19 and 23 on fresh copies. The contact and private answer are hidden. Select output D or F by a fair draw on each arm. Book the transfers onto inputs B and D of a separate five-holder detector A–E. Use the direct routing first, then separately the supplied common filter. The detector repeats BC, AB with CD, DE. A (observer 0, offset 1597151118) opens at its own detector writes 2,5,8,11,14,17. E (1597150788) opens at 3,6,9,12,15,18. Each stops checking at its first hit. Exchanges continue. Both detectors must operate even when only one is read. Misses stay in all denominators.

Let x be the probability a selected input carries a mark. Conditional on presence, represent its two private answers by a unit-trace matrix ρ. The self comparison gives q = 2 tr(ρ²) − 1. In the two-input exchange calibration the two orders interfere in proportion to tr(ρ²), since the exchanged term traces a swap against two independent copies. The five frequencies for blank, left alone, right alone, parallel and orthogonal calibration inputs therefore enter with weights

    (1−x)²,  x(1−x),  x(1−x),  x²(1+q)/2,  x²(1−q)/2.

From the local calibration table the first opportunity has frequency F = ax. A later opportunity has frequency G = Lx + (H + Dq)x².

| Reader | Detector writes for F, G | a | L | H | D |
|---|---|---:|---:|---:|---:|
| A | 2, 5 | 1/4 | 1/8 | 1/16 | 1/32 |
| E | 3, 12 | 3/8 | 41/512 | −33/32768 | 67/8192 |

Use x = F/a, then q = (G/x² − L/x − H)/D. Both frequencies count first hits **per launch**, including every earlier failure. These two readings predict the other five bins including misses to within 10⁻¹³ in the rounded tapes. Solving separately for all four nonblank weights from opportunities 1,2,3,5 recovers q within 10⁻⁸, without imposing equal arm occupancy in the inversion.

## 2b · What one static centre predicts

The centre tested is the equal-answer comparison I/2 in each detector's chosen calibration. In the normalized two-answer overlap, pairing the mark with this centre gives cosh d = 1/√(1−q). The proposed static optical identification then gives the areal radius r/R = tanh d = √q. This uses the [static radial dictionary](conformal_echo.md). Neither receiver's address identifies this centre physically.

On a de Sitter hyperboloid of radius R, the ambient acceleration of a timelike geodesic is normal to the hyperboloid. Differentiating X·X=R² twice with X′·X′=−1 in proper length gives X″=X/R². Its three spatial components in the chosen static patch, divided by R, form v with |v|=r/R. In dimensionless proper length s,

    v(s) = a₀ exp(s) + b₀ exp(−s),
    (|v|²)″ = 2 |v′|² + 2 |v|² ≥ 0.

For a null geodesic the second term vanishes in affine parameter. A middle reading cannot exceed both endpoints, for **any three ordered stops**. No common rate, equal gaps or unit conversion enters the sign test. It would also hold for a strictly increasing function of this radius.

## Which peaks survive?

Assume total absolute error at most 5 × 10⁻⁷ on each of F and G, with exact calibration and matched independent copies. The reader verifies 2G > Lx throughout each error box. Thus q decreases in F and increases in G. It encloses q by rational arithmetic and requires the lower bound at the middle to exceed both neighbouring upper bounds.

| Hidden case | Direct, A and E | Filtered A | Filtered E |
|---|---|---|---|
| 0 | 11, 19 | 7, 19 | 7, 19 |
| 1 | 7, 19 | 7, 19 | 7, 19 |
| 2 | 15 | 7, 19 | 19 |
| 3 | 11 | 19 | 19 |
| 4 | 11, 19 | 19 | 19 |
| 5 | 7 | 7, 19 | 7, 19 |
| 6 | 11 | 11, 19 | 19 |
| 7 | 11, 19 | 19 | 19 |
| 8 | 7, 15 | 7, 19 | 7, 19 |

Entries are source writes. Every direct case has a certified peak with margin above .060 in q, every filtered case above .029. The receipt also lists peaks against any earlier and later stop. With a 10⁻¹² allowance the filtered readers both resolve 17 adjacent peaks. At 10⁻⁶ the two-bin bound leaves filtered cases 3 and 8 unresolved at E. These are required tolerances around calculated probabilities, without a sampling claim.

**Control.** At fixed x = 1/8 and unchanged detector route, vary only the mixture to give q = .25,.75,.25. The reader recovers a peak with constant first-bin probability. A permitted geodesic with v along a single axis equal to sinh(s)/2 at s = −ln 2, 0, ln 2 gives 9/64, 0, 9/64 and passes.

The earliest opportunities remain fixed. Later first-hit frequencies depend on exchange and detection. They supply neither a propagation delay between source positions nor a trajectory of an individual mark. An average over launches, taps and survival can change even when each component obeys free motion. The test excludes only this identification of the aggregate with one geodesic at the chosen centre. A different centre, accelerated motion and the signal-to-length calibration remain separate questions for OW-27.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.timing_radius"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timing_radius"
# Optional verification against the original four carrier files
.venv/bin/python -B -m "$m.timing_radius" --verify model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
~~~
