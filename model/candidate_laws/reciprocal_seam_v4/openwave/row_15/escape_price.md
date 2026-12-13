# Two reports at the same floor have different duration responses

**At count 20 the split response exceeds the compact response by more than .076 radians per sweep for every classical mixture of N and P launches.** Within either class all minority amplitudes can interfere. Within P alone the bound rises to .863. A coherent combination across the two classes reverses the ordering. Both terminal reports cost exactly 1/9 on the final visit.

[Predicted binary frequencies](escape_price.json) · [Calculation](escape_price.py) · [Checks and controls](test_escape_price.py)

## Same launch, different terminal reports

Use the [six signed launches](../row_13/escape.md#one-launch-and-one-release) on holders 1557806156 through 1557806862. Keep both vacancies and the companion mobile, the fixed zero exterior, all eleven electric writes and parked faces. Four matched continuing counts including waits make one sweep. These simulated follow-ups use Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

* **Split.** Require the [two central vacancies and two alternating colour triples](../row_13/escape.md#the-price-that-the-observers-can-certify), with squared cut sum Q=12.
* **Compact.** Require [central positive reports, zero middle cut, Q=12 and even signs on all three rank pairs](../row_13/intact.md#what-the-three-pairs-contribute). Use the coherent sign test. All eight charged reports then occupy sites 2 through 9. The [support check](../row_13/intact.md#why-the-terminal-geometry-suffices) excludes a prior completed count with adjacent vacancies separating neutral charged groups on the free arm at 20. Other forms of breakup remain possible.

At both reports the last exchange on 5–6 is even, so the last generator gives exactly 12/108. To compare the preceding exposure, use the same input distribution on two sets of fresh trials for each report Z.

1. Leave the release alone and record the hit rate p of Z.
2. On separate copies choose one of the n sweeps uniformly. From that sweep choose a single binary probe. Give each of its four visits weight 244/108, each of its eleven active contacts weight π/2 and an always-no probe the remaining weight, out of 27. Before the chosen visit ask whether Q reaches a uniformly random integer from 1 to 244. Before a chosen contact ask for the odd exchange sign including its write. **Measure only the selected bit**, preserving all alternatives with the same answer. Resume the usual visits, including the one probed.
3. On a terminal hit Z score the bit as received. On a miss score a fair random bit. Let h be this second frequency of yes across all attempts. The inferred response is

       A = 27 (p + 2h − 1)/(2p).

The binary probes and coherent preparations are supplied. The [one-contact calibration](calibrated.md) checks the coefficients π/4 and 1/108 on the registered short branch. The number 27 sets the sampling weights and cancels with exact calibration.

## Why a single sharp comparison suffices

At the chosen instant let ψ be the input there, L the remaining motion including that visit followed by projection on Z, and J the yes projector. Subtracting the joint no-and-hit rate from yes-and-hit gives

    ‖LJψ‖² − ‖L(I−J)ψ‖² = 2 Re ⟨Lψ,LJψ⟩ − ‖Lψ‖².

The free hit rate restores the last term. This identity retains the disturbance of the probe. Adding the two probed hit rates instead would generally give the wrong normalization.

Let U(d) denote a sweep with all visit durations multiplied by d. Write F(d)=Z U(d)ⁿ V for the free transition from the six launches V. Each visit has generator H=Q/108+(π/4)Σ(I−S). The weighted sum of the yes projectors at a visit gives precisely H, since 12≤Q≤244 and the odd projector is (I−S)/2. The product rule inserts H just before that visit. Thus for launch x at d=1,

    p = ‖Fx‖²,     pA = Re ⟨Fx,i(∂d F)x⟩/n.

This is a signed response of the selected amplitude to extending all visits. No physical duration is tuned. A fixed unitary relabelling of the output leaves it unchanged. A common added price per sweep shifts both responses equally. Including the complementary outcomes with their free probabilities recovers the mean of the visit generators averaged over the n sweeps. The selected response alone need not be a positive history average. The result supplies neither a conserved breakup threshold nor separate rest prices of the nines.

## Uniformity, mixtures and controls

Use the [36 launch probes](../row_13/escape.md#how-36-binary-frequencies-suffice) to reconstruct the Hermitian forms G,B giving p,pA on splits and H,C giving p,pA on compact reports. In this section H denotes a probability form. The [integer test](test_escape_price.py) uses the frequencies rounded to trillionths. At 20 the split and compact probabilities exceed 50 and 3 per million respectively within either class. Both nominal responses lie between 0 and 15.

Take two class labels i,j independently from N,P. Subscripts denote restriction to a three-dimensional class. Strict leading minors give the following inequality on each whole nine-dimensional tensor product.

    Bᵢ⊗Hⱼ + Hᵢ⊗Bⱼ − Gᵢ⊗Cⱼ − Cᵢ⊗Gⱼ > b (Gᵢ⊗Hⱼ + Hᵢ⊗Gⱼ)

Here b=.079 for N,N, .866 for P,P and .459 for N,P or P,N. For a fixed class, evaluate on two independent copies of its input density, pure or mixed, and divide by twice the product of the two hit rates. For a class mixture evaluate each pair on its own product density and sum with the two class probabilities multiplied. The left side then gives twice the cross-multiplied difference of the two readings. Dividing by twice the product of the mixed hit rates proves the smaller .079 bound. No assumption about equal success rates across classes is needed.

| Launch | Stop | Split | Compact | Difference |
|---|---:|---:|---:|---:|
| N with minority A | 12 | 11.946 | 12.027 | −.081 |
| N with minority A | 20 | 12.426 | 11.995 | +.431 |
| (N_A − i P_C)/√2 | 20 | 12.371 | 12.549 | −.178 |
| Same with an unread class mark | 20 | 12.557 | 11.988 | +.568 |

These retrospective controls use the same two reports. At 20 a negative difference witnesses coherence between launch classes under this preparation and calibration. Earlier stops can reverse the sign without that coherence. The tests separately difference the two-site rotations at d=1±10⁻⁶ on the cross-class launch.

## Resolution

With total error ε≤10⁻¹¹ per binary frequency including propagation, calibration and rounding, each three-input probability form changes by less than 7ε by row sums. The pA form changes by less than 284ε. With p above 3 millionths and nominal A below 15, the error in each quotient is below 389ε/(.000003−7ε) < .0013. Subtracting twice this gives the bounds at the top. For the coherent control use 16ε per probability form on six inputs and p above 5 millionths. At 12 the indicated basis input has p above 2 millionths. Both reversals survive. This is an assumed resolution on predicted rates. It gives no laboratory sample count.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.escape_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_escape_price"
~~~
