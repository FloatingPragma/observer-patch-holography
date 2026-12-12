# Does a double accumulate the same phase as its two products?

**The partners can test this with three contacts and no choice between service and silence.** The field alone gives zero phase difference. A planted difference of 1/36 radian per record changes the two correlations from (0.433013, 0.433013) to (0.425902, 0.439789) after one wait. The calculation leaves the material contribution unassigned.

[Which additional rate would fix the weak price?](REFERENCE.md) · [All outcomes](readings.json) · [Reader](measure.py) · [Exact contraction and controls](test_split.py) · [Earlier comparison with a timing controller](../README.md)

## The three contacts

Use [the same opening](../../light_balance/support/medium/README.md) on Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A is 1553752664, H is 1553752688. The archive records zero transfer on this opening. The following rates are calculations on fresh copies, keeping both coins private.

1. A and H open the double and vacancy (b). H records neutral for the unshifted lower and upper (s), negative for the moved upper and lower (m). Assign the first sign r = +1 for s and −1 for m.
2. Apply the [c1 inverse](../../../row_23/pair_response/README.md). H copies **only** whether it is charged. This separates m while leaving b and s coherent. Wait n matched continuing records at A and H.
3. At H apply the [two opposite port pulses](../README.md#a-comparison-that-can-detect-a-phase) with either common sign. They give a phase exp(∓iπ/6) on a weak single and 1 on vacancy. Apply the forward echo. Score b, s and m as 0, +1 and −1. Average that score times r over every trial.

Finish all remaining primary services before the inverse. After the first split all are quiet. A restored double faces vacancies at H and at 1553752667. **A fresh service on either would split it again.** The hold therefore uses a booked echo after the primary pass, with field steps only during the wait. It requires a coherent private collar, coarse charge flags and no copy of blank versus s. The [registered construction](../../../../SPEC.md#declared-construction) supplies reader operations. The released runner does not run this sequence.

## Why the electric part drops out

Absorb the strict signs in s and m. The echo swaps b with (s+m)/√2 and fixes (s−m)/√2. After the inverse the word for sign r is b/√2 + r(s−m)/2. The immediate inverse removes the initial electric displacement in the dressed basis. During the wait b and s have identical charges and zero shift, hence identical field evolution for any common field. The marked m history contributes equally to the two final signs. [The symbolic check](test_split.py) also permits arbitrary constant phases on both directions of the swap and on the orthogonal word, provided the inverse is matched.

Let χ be a possible extra phase per wait on s relative to b, with factor exp(−iχ). Let δ include any common fixed pulse error. The two sign correlations satisfy

    C±(n) = cos(nχ + δ ± π/6)/2
    Z(n) = (C+ + C−)/√3 + i(C− − C+)
    χ = arg[Z(1)/Z(0)] modulo 2π,    Z(2) Z(0) = Z(1)².

Both settings use two pulses at each n. A common 0.37 radian error per pulse or a fixed timing offset cancels. Even separate constant errors per setting leave C(2)+C(0) = 2 cos(χ) C(1). A third wait in place of the second fails the complex check on the planted signal. Copying blank too erases the correlation. With calibrated settings and absolute error ε per correlation, the phase difference error is at most 2 arcsin(8ε/√3) near the ideal visibility. At ε = 0.001 this is below half the planted separation. These are design tolerances.

The c4 field factors give χ = 0 in this comparison. A material hold generating χ = (L+U−D−V)/3 would require its own calibration. A collar phase growing with n reproduces every bin of that signal. Even an isolated split energy leaves L and D free to shift together. Neither the [placement gap](../../light_balance/support/medium/README.md) nor the planted phase measures the rest energy of L.

From RER with the [mounted archive](../../../../RUNS.md#local-data-and-collider) and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.split
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_split"
~~~

The tests use the deposited records alone.
