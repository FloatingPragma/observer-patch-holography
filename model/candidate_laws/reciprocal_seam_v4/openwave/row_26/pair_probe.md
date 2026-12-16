# A collision can change strength at fixed angle

**The two receivers see different joint returns when the neutral preparation changes. Their calibrated colour overlap stays the same.** The raw response has the positive, zero, zero pattern suggested by the [area test](profile_area.md). The same experiment explains how that pattern arises without a change of bearing.

[Calculation](pair_probe.py) · [Probabilities](pair_probe.json) · [Independent evolution](test_pair_probe.py) · [First meeting](../row_27/colour_registration.md) · [Orientation control](../row_27/ruler_trial.md)

## 2a · Let two probes meet without measuring the path

Use the [registered neutral preparations](visitor_echo.md) on Level 202 r13952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Supply two +1 visitors in thirds at the enrolled side neighbours of 2 and 4, then independently of 3 and 5. The [exterior stays balanced](../row_27/visitor_balance.md). All active fields begin at zero. At the end of four periods both neighbours report whether a positive charge is home. Record the joint yes probability over all trials. On 1235 at 24 and 21352 at 35 this takes 16 continuing writes, elsewhere 12. These are ideal simulated follow-ups on fresh copies with the enlarged calendar.

Set the input colours by the directions 23 and 45 or 32 and 54 respectively. On separate copies use the first possible meeting to determine their overlap ξ. Also run the joint return with identical colours and with orthogonal colours. Call those rates p₁ and p₀. Every successful path leaves the colours in their original or exchanged order. Its amplitude is independent of the colour labels because both have the same charge and the source letters are neutral. If A,B are the two sums of path amplitudes, the direct terms give p₀ and the interference gives D=p₁−p₀. For unit colours u,v the overlap of their ordered products is |⟨u,v⟩|². Consequently

    p = p₀ + ξD .

This holds for any neutral preparation at every stop under the stated exchange and charge-only terminal test. The calculation compares the distinct- and identical-colour sectors on all twenty launch columns. It separately propagates the two prepared port rays, summing over the outgoing colours before checking the formula. Independent exponentiation also tests coherent inputs of swap means 0 and 1/2. With either probe arrangement D vanishes in the first two periods. At period four |D| exceeds .0006 on all tested arms.

## 2b · Remove the changing transmission

Use the [equal-total changes](profile_area.md) F and R. Write Δ for high minus low within an arm. In the two columns below take the F change of p₁−p minus its R change. On separate copies recalibrate p₀ and p₁ at each preparation.

| Guide | 24 | 35 | (p−p₀)/D at both settings |
|---|---:|---:|---:|
| 1235 | .000160023 | .000159902 | .0763932 |
| 1544 | 0 | 0 | 1 |
| 21352 | 0 | 0 | 1 |

Changing the source changes D. Even the two profile-preserving controls N and V affect D. Here N is minus the normalized [complement](shared_source.md), V the [other unit direction](regional_null.md) with c=b=0 orthogonal to N. The two spreads distinguish these directions jointly. On either placement four [single-visitor returns](probe_rank.md) at site 2 predict ΔD across the full matched family. Their largest absolute coefficient sum is below 11.34. The predictor uses the registered operators restricted to the four allowed directions, without fitting any measured arm.

Each raw column uses eight probabilities. Errors of 10⁻⁶ on each give at most .000008 on a column. The recovered ξ has error at most 2ε/(.0006−2ε) for per-rate error ε below .0003, since the ideal p is a convex combination. These are resolution requirements. Supply the same apparatus and calibration on both arms.

The [same-spectrum preparations](shared_source.md) reproduce the same two columns. Their gain magnitude exceeds .00067 on all six placements and the recovered overlap again stays fixed. The full preparation spectrum cannot explain the change in transmission.

**What the control excludes.** Both raw contrasts vanish where the prepared rays coincide. The ratio agrees with the independent first meeting for every source. Even the nonzero raw F and R responses have opposite signs. This comparison establishes a material effect on transmission. A proper area or clock response would need a separately calibrated spatial or timing reading. None follows from these collision probabilities alone.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.pair_probe` from RER.
