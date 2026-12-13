# How many observation times does the charge profile need?

**Three suffice and two cannot work** for one common lottery of whole-sweep delays on the [four low lines](low_four.md), if every launch and starting offset must give the inner signs. Pick 0, 9 or 12 further sweeps with equal probabilities. The same appointments separate each of the two charge readings from a mixture of independently coloured fragments. This is a statement about fresh trials. [Keeping an earlier record](recorded_groups.md) changes the experiment.

[Sixteen frequencies or signed means per comparison](three_delays.json) · [Calculation](three_delays.py) · [Bounds on all inputs and delays](test_three_delays.py)

## What to record

Use the [occupied guide and free visits](steady_pair.md) from 1557806147 to 1557806862. The archived contacts and priorities use Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up with zero exterior, all writes and all nine contacts. Each holder counts continuing records including waits. Pick a starting count without measuring the passing groups. Draw the additional delay independently, in units of four counts.

At the final stop use groups 012, 345, 678. Record B if each has two positive colours. Record T if B holds and the three colour pairs all give even signs. Separate B and T into N and P by the total charge of the first nine, zero or +1. Score the charge on seat 4 and the sum at 2 and 6 in units of e on successful T trials, assigning zero on every miss. The charge questions leave the within-pair colour alternatives indistinguishable. Divide the accumulated scores by the number passing the corresponding T gate **after** pooling the delays.

For each charge class write X = Pr(T) − Pr(B)/2. This is at most zero for a classical mixture of [two alternating colour determinants](collective.md) at readout, even allowing any division dependent on the observed positions. At most one half would pass T on each valid layout. Coherent sums of partitions can pass.

| Appointment | What every input gives, including misses |
|---|---|
| Any single count | X_N + X_P > .0046 and X_N > .0010. Some inputs give X_P below −.0026. |
| Equal chances of 0 and 3 more sweeps | X_N > .0030 and X_P > .0002. |
| Equal chances of 0, 9 and 12 | X_N > .0107 and X_P > .0024. N has mean centre above +.01 and intermediate shell below −.005 per pass. P has mean centre above +.04. |

The two shorter appointments above test a collective signal, with no guarantee of both profile signs. The three-delay construction was selected after exploring timing choices. It minimizes the number of supported times in this class. It need not minimize waiting time. Both charge outcomes are possible on every launch. Establishing two distinct free bodies, the sign of the entire exterior shell and a rest-mass ordering would require additional evidence.

## Why two appointments fail even at arbitrarily late times

Represent each signed mean on the four inputs by a Hermitian matrix A. Recover its diagonals from the four pure launches and its off-diagonals by the [pairwise calibrations](steady_pair.md#why-the-bounds-have-no-last-sweep) with relative phases 1 and i. Each sweep acts diagonally by its measured phases. Thus choosing a delay multiplies entry ij by the relative multiplier of columns j and i raised to that delay. The minimum eigenvalue after averaging bounds every input, including those entangled with unread records. This proves the table using the three specified finite lists of delays.

For the converse take eight matrices, the neutral centre and the **negative** intermediate sum at each of the four offsets. Success would require all eight averages to be positive. Absorb the earlier appointment into the freely chosen input. Allow the second to use **arbitrary** relative phases D = diag(1, exp(iθ₁), exp(iθ₂), exp(iθ₃)) and any weight p between zero and one. This includes every whole-sweep delay, even without assuming the calibrated phases are exact.

The [test](test_three_delays.py) bisects the three angles and the weight together. For each box and each A, choose a unit trial vector v at the centre using the least eigenvector of (1−p)A + pD†AD. A negative upper bound on even one such trial throughout that box excludes success. For a fixed v put hᵢⱼ = conjugate(vᵢ) (D†AD)ᵢⱼ vⱼ at the centre. The unturned mean a is constant. For angular half-width r, the turned mean is bounded above by

    b = Re sum hᵢⱼ + 2r sum_{j>0} |Im sum_i hᵢⱼ|
        + (r²/2) sum_{i≠j} |hᵢⱼ| (dᵢ+dⱼ)²,     d = (0,1,1,1).

The linear term collects equal angles. The remainder uses |exp(ix)−1−ix| ≤ x²/2. With weight half-width w the mixture is at most a + p(b−a) + w|b−a|. The full cover returns an upper bound below −.0001 on a witness in each box. The witness input and offset may depend on the box. This rules out even the two strict signs at zero threshold with **one common timing distribution**. It leaves adaptive choices, offset-specific protocols and coherent receivers open.

The receipt uses billionths for the rates, signed means and multiplier angles. Assume operator error at most .00001 per reconstructed mean as in the [four-line calibration](low_four.md), angle error below 4 × 10⁻⁹ and at most .000001 further arithmetic error on scalar bounds. The largest finite delay adds at most 2 × 12 × 4 × 10⁻⁹ times the score norm. The exclusion needs no angle calibration. These are conditional numerical inequalities.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_three_delays"
~~~
