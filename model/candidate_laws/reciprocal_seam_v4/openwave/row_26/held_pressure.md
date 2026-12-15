# Which comparison does the steady pressure miss?

**All five adjacent pair rates and all six site scores can stay fixed at every visit while the entropy of the logical colour readings changes to first order.** One more comparison between 288 and 290 recovers the missing change. It uses the same terminal letters.

[Exact readings](held_pressure.json) · [Construction](held_pressure.py) · [Independent detector checks](test_held_pressure.py) · [Half-guide reference](three_balance.md)

## 2a · The held comparison

Keep the [occupied Level 4 chart](six_radii.md) of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. In order, 288, 291, 290, 481, 483, 480 label their records 0…5. Count A on 12 and 34, then B on 01, 23 and 45, including waits. Use fresh copies at the chosen stop. All six report colours in the same terminal basis. Use separate copies for the [site scores](steady_source.md). These are calculated follow-ups with supplied singlet preparations.

Start at the balanced reference. Vary the mixture of the five sweep modes as specified below. The reference repeats after either visit. The two new preparations repeat after **BA**. They change at the intermediate stop, yet the following readings agree between stops.

| Comparison | Minus arm | Reference | Plus arm |
|---|---:|---:|---:|
| Equality on 01, 12, 34 or 45 | 4/17 | 4/17 | 4/17 |
| Equality on 23 | 1/17 | 1/17 | 1/17 |
| Equality on 02 or 35 | 2473/11016 | 4/17 | 2711/11016 |
| Determinant probability on each half | 605/8262 | 1/17 | 367/8262 |

The [three active odd means](steady_source.md) are o=m=9/17 and i=15/17. At both origins the site scores in path order are (18,27,33,33,27,18)/17. Thus the [mean pressures, currents](stress_balance.md), conserved sum 156/17 and active exchange action derivatives agree across preparations. This comparison fixes means, leaving higher correlations free.

The 02 comparison alone differs by 7/324. Absolute error .005 per arm separates it. To infer each half's determinant weight p independently use the [singlet identity](three_balance.md) on its three internal pairs,

    p = 1 − (4/3)(e₀₁ + e₁₂ + e₀₂),

where e is a same-name frequency. Its difference is 7/243 in magnitude. With absolute error .002 per pair and arm the difference costs at most .016 in error. No time calibration between different experiments is needed. The uncertainty requirements include preparation and detector errors.

## 1 · Constructing the two mixtures

Work within the five-dimensional colour singlet space. Let I denote its identity and ρ* the balanced reference (I+12Z)/17 of the [half-guide calculation](three_balance.md). Remove the common electric phase from the sweep F=BA. Use the Hermitian real and imaginary parts of F and F², with the adjoint in the physical inner product. Define

    X = −I/60 + (29/120) Re F + (97/60) Im F + (17/10) Re F² + Im F²,
    ρ(t) = ρ* + tX,           t = −1/54, 0, +1/54.

The [exact calculation](held_pressure.py) gives tr X=0 and tr X²=682/75. Hence |t| ‖X‖ ≤ √(682/75)/54 < 1/17, the smallest reference eigenvalue. Both signs are physical. X commutes with F. In a common eigenbasis of F and ρ* prepare a mode with the corresponding eigenvalue of ρ(t) as probability and leave the mode choice unread. This assumes the ability to supply those normalized modes.

For X and AXA† the trace against each adjacent odd projector is zero. Against the odd projector on 02 or 35 it is −7/6. The calculation checks the ordered site scores separately. At an interior site with active odd projector P, opposite odd projector R and turn T=I−(1+i)P, the score is P+2T†RT. The end score is twice its incident odd projector. The [tests](test_held_pressure.py) also apply the visits on the 90 words and read the probabilities directly. Sweep recurrence extends the two stops to every age.

**Why one extra pair suffices.** Use the five columns I, Re F, Im F, Re F², Im F². Take their traces against I, the three odd projectors on 01, 12, 23 and the determinant projector on 012. The determinant of this table is −35/64. The columns are independent. As functions of a unitary on five dimensions this requires five distinct eigenvalues. The columns therefore span every Hermitian operator commuting with F. Within this sweep-steady class the three pressure means and normalization leave one direction undetermined. Adding 02 fixes the determinant probability and resolves that direction. The three-pair formula for p itself needs only the singlet hypothesis.

## Which premise survives?

At the balanced reference the derivative of p is −7/9 per unit t. The [logical entropy derivative](three_balance.md) is therefore −(7/9) ln 8, and the edge derivative is its opposite. Their sum still vanishes. These are tangent statements. The full half entropy decreases away from its maximum.

The new comparison rules out identifying the logical entropy response with a fixed weighted sum of the measured pressure and site means on all sweep-steady singlets. Any proposed regional generator using those data alone misses this variation. The 02 reading supplies the missing correlation, but the two holders have no direct active contact. The [action variance measurement](action_second.md) also detects it without an extra instrument. Interpreting this correlation as physical stress, selecting the reference, identifying an independent area and maintaining proper volume remain separate premises. A restriction to preparations unchanged by each visit would exclude these two arms.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.held_pressure"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_held_pressure"
~~~
