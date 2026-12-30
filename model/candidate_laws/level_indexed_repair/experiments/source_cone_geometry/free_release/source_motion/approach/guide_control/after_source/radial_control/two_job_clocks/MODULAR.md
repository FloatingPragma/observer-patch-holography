# Can Y use its own interval modular clock to settle the timing question?

Y's notebook gives a test of a specific clock construction from the OPH gravity paper. Suppose increments of Y's incoming-credit count parametrize equal increments of its modular flow on **one fixed interval**. The reconstructed date on that interval is then a fractional linear function of exp(κj) for credit index j. We also test the affine limit and the alternative of counting every incoming or outgoing entry. The lab hypothesis under examination identifies equal periods of the paid motor *as received by Y* in those same dates. All comparisons below take place at Y. [Paper statement](../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2132) · [Earlier interval-clock test](../../../../../../../../horizon_inference/ow28_closure/return_drift/modular/README.md)

**Three marks would suffice inside the gate.** Set the reconstructed dates of motor marks at entries 13, 15 and 17 to 0, 1 and 2. Let x be the date at which Y receives the science ticket at entry 14. Y forwards it at entry 16, after the motor mark at date 1. The four entries 13, 14, 15, 17 have consecutive *incoming-credit* indices. For any increasing projective-exponential clock on a single finite branch, their cross ratio
\[
R=(t_2-t_0)(t_3-t_1)/[(t_1-t_0)(t_3-t_2)]
\]
is (z+1)²/z ≥ 4, where z = exp(κ) > 0. The same cross ratio of 0, x, 1, 2 is (2−x)/x. Hence x ≤ 2/5, and **the science receipt precedes the next motor mark by at least 3/5 of a period**. That exceeds the 1/18 needed for the [near-fork timing test](README.md). No remote clock phase enters the interpolation.

**A fourth measured mark rejects extending this calibration by one period.** Entries **12, 13, 15, 17** are consecutive motor marks. Four equally spaced dates have R = 4. The actual credit offsets are 0, 1, 3, 4; the actual all-entry offsets are 0, 1, 3, 5. Fractional linear maps preserve R. Substitution gives:

| Index assigned equal modular increments | Required R on the measured four marks | Lower bound |
|---|---|---:|
| Incoming credits | (z + 1 + 1/z)² | 9 |
| All notebook entries | (z² + z + 1)(z² + 1)/z² | 6 |

For the second bound, subtract 6 and multiply by z² to obtain (z−1)²(z²+3z+1). Both affine limits attain their lower bounds. This test also allows a quantitative error budget. If each of the three received motor periods lies within a fraction ε of one period, their largest possible R is 4/(1−ε)². The incoming-credit choice requires at least **33⅓%** tolerance, the all-entry choice at least **18.35%** (rounded). These bounds constrain the chosen clock interpretation and the instrument calibration together.

The local 3/5 inference therefore cannot close the timing premise using a single such clock and uniform received motor periods across all four marks. A changed interval, different modular increments per recorded event, or varying received motor periods remain possible. Independently timing the science gate tests those alternatives. The result concerns the conversion of this observer's records to elapsed durations. The underlying OPH modular-flow theorem retains its stated hypotheses. [Replay both native archives](modular.py)

[Lean checks of the projective difference identity and clock bounds](ClockMarks.lean)
