# How cheaply can the nine divide while the companion stays put?

**Every independent division costs more than 4.59582 for a neutral nine and 4.91433 for a positive nine**, in stationary duration units per sweep. Both minima exceed the [intact nine readings](../row_15/nine_meter.md). A switch experiment detects a change in how this cost is measured for every division. The difference between minima alone cannot establish a dissociation energy.

[All divisions and port frequencies](nine_split.json) · [Direct propagation](nine_split.py) · [Independent fragment calculation](test_nine_split.py)

## Keep the field when a link falls silent

The [signed ten](steady_pair.md) use holders 1557806147 through 1557806862 on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated control on the recorded contacts and priorities. Start just before A with zero exterior and parked faces. Keep every write and all four continuing counts including waits.

Number seats from zero. Disable exchange on link 8 throughout. The companion at 9 holds an upper U for N and a lower L for P. Seats 0–8 thus carry total charge 0 or +1 in units of e. They contain six positives C and either one U and two L or two U and one L. These labels specify supplied preparations.

Withhold one more exchange, on link c−1. Three positives in an alternating colour determinant must be on each side, so c ranges from 3 to 6. A left group with l lowers has charge q = 1−l. Its last cut reads 3q in thirds, which is also the starting flux for the right fragment. Count this cut once. Link 8 contributes 0 for N or 9/108 for P at **each** of the four visits. No charge offset is fitted.

At each visit on fresh copies sum every squared cut in thirds divided by 108 and π/2 times each active odd exchange frequency. Sum the four visit means on a repeating sweep line to calibrate its stationary price. Measure a general mean by resolving those lines with their calibrated scores. Equivalently this is the infinite sweep average of the visit sum. The line preparation, coherent comparisons and calibration are supplied.

| Left size c | Lines | N minima by left charge q | P minima by left charge q |
|---|---:|---|---|
| 3 | 60 | +1 → 5.936588 | +1 → 7.366548 |
| 4 | 120 | 0 → 4.595823, +1 → 5.370525 | 0 → 4.969344, +1 → 6.413016 |
| 5 | 120 | −1 → 5.370525, 0 → 4.595823 | 0 → 4.914338, +1 → 6.009229 |
| 6 | 60 | −1 → 5.936588 | 0 → 5.400857 |

The calculation projects the ten-holder generators directly onto all placements at each fixed division. It checks that exponentiating there reproduces the full native turns, including electric waits. The test separately constructs each fragment with its incoming flux. Two neighbouring positives within one fragment exchange with sign −1. With the dividing exchange off, both the instantaneous and averaged prices add across fragments at fixed q, and different charges stay in separate blocks. Thus the minima include coherent and entangled inputs at each cut. The cut itself is an apparatus choice.

## Reconnect just the dividing link

First compare two inputs with left charge zero in **both** arrangements. The first three positives and the last three carry their alternating tensors. Moving the cut reassigns only a neutral U. All wires, charges and clocks at preparation are unchanged.

| Input including companion | 4 + 5 | 5 + 4 |
|---|---:|---:|
| N LCCCULCCCU | 9.314053 | 9.239057 |
| N CCCLUCCCLU | 9.239057 | 9.314053 |
| P LCCCUCCUCL | 8.856073 | 8.914557 |
| P LCCCUUCCCL | 8.693325 | 9.281040 |

The two means reverse order within each class. No meter blind to the cut can give both orderings, even allowing a different increasing conversion of its mean for each cut.

For a stronger check on **each** of the twelve allocations separately, take the [two-arm control](steady_bridge.md#even-a-fixed-division-encounters-a-discrepancy). Let F be the divided stationary meter and U the joined nine sweep. With y the listed sharp layout, prepare the successful branch t = (F/16 − I)y. This is a contraction since the price lies between 0 and 21. Compare the ports

    ‖t + z Uy‖²/4,     ‖y + z Ut‖²/4,     z = 1, −1, i, −i.

Include branch failures as misses. Retain the full propagated norm even when the moving arm leaves the determinant space. These comparisons require matched clocks, phases and erasure of arm marks. Opposite-port differences, subtracted between experiments and multiplied by 16, give the real and negative imaginary parts of

    ⟨Fy, Uy⟩ − ⟨y, UFy⟩.

Leaving the exchange off gives zero. Reconnecting gives modulus above .068 in every allocation for the respective control, selected by searching the sharp layouts. A Hermitian price J conserved by U would give zero. By Cauchy, **‖(F−J)y‖ > .034**. This excludes transfer of the entire action of F on that input. Equality of one mean at a fixed cut, additional switching work and different breakup products remain open.

## Replay and accuracy

The receipt uses billionths. Multiply the probabilities in `least` and `sharp` by 32 to obtain costs. The computed chords within each divided sweep exceed .00012, with residual norms below 10⁻¹². Allow another 10⁻¹² for assembly. Unitarity gives disjoint spectral disks, and projection off the selected line bounds each column error up to phase by √2 × 2 × 10⁻¹²/(.00012 − 2 × 10⁻¹²). With visit sum norm below 21 allow .000002 per line price including rounding and up to 10⁻⁷ additional numerical price error. The control tests allow .00001 absolute error per probability including preparation and readout. Mean differences cost at most .00064 and the complex contrast at most √2 times that allowance. These are conditional numerical bounds.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_split"
~~~
