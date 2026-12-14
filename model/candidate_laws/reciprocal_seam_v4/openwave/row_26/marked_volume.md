# One reading at 291 calibrates the centre response

**When 291 records a colour during its wait, the measured transmission slopes predict the energy change at 481 with one coefficient on every stationary launch.** Without that record the same comparison fails. The difference also appears in the work on the next contact. This matters for interpreting the instrument as a spatial survey.

[Records](marked_volume.json) · [Calculation](marked_volume.py) · [Native checks](test_marked_volume.py) · [Unmarked control](gain_stress.md)

## 2a · Six trials with the same extra record

Use the [three paths](three_gains.md) on 291–290–481–483–480, the correlated reference and stationary inputs. The receipt pins the Level 4 chart, manifest and launch records. These are supplied simulated follow-ups. Use independent copies and count visits A,B,A from release.

* Keep the forward tags at launch and their readings at two. Use the reversed paths from one to three on separate trials. Each gain is six times the difference of the tag and blank hit rates.
* **On every trial** just after A, 291 makes a sharp, repeatable colour measurement in a uniformly drawn one of the four common bases. Keep every answer. Choose the basis independently of the signal. No setting depends on its answer. In the reverse trials the replacement comes after this read.
* Measure the [first contact entropy](contact_clock.md) H and [outer and inner repeats](stationary_pair.md) separately on original copies. The entropy includes the two leader colours, change bits and waiting colour of the first A, conditional on basis. It excludes the later mark at 291. The local repeats give the active odd probabilities o,i and the energy E=o+2i and longitudinal pressure S=o at 481.

### Which signal changes?

291 waits throughout B. Its extra measurement cannot affect the forward receivers. Of the reverse receivers only 291 can see the change at three. Its next contact with 290 is disjoint from 481–483. These statements use the **unconditional** rates. The [test](test_marked_volume.py) explicitly includes the reading in all six routes on the full 243 words.

On any local matrix X the average measurement acts by

    Φ(X) = (X + tr(X) I)/4.

This follows from the [four bases' second moment](first_replies.md). The A turn preserves its pair sign. Replacing just one member by an independent mixed colour gives odd rate 1/3. Thus the outer sign seen in the reverse 481→291 experiment becomes 1/3+(o−1/3)/4. In L,M,R path order the gains are

    forward = (a,a,b),     reverse = (c,a,a),
    a=(2+3o+3i)/4,         b=(1+3o)/2,       c=1+(b−1)/4.

Use the same response ratios A=a⁻² for the first two forward settings and V=1/(a²c) for all three reverse settings. Let primes be first variations at the reference, with a=b=c=1. For Σ=2V′/3−A′, direct differentiation gives

    A′ = −3(E′+S′)/4,     V′ = −3E′/4 − 9S′/8,      Σ = E′/4.
    H′ = −ln(2) A′/6,     H′ + ln(2) V′/9 = ln(2) E′/24.

The first equality for H uses the log ratio in the independent joint record. Its slope at fixed response volume is now proportional to the central energy. No probability was rescaled to impose a volume change.

| Direction from reference | c | Σ | E′ by repeats |
|---|---:|---:|---:|
| Random odd pair | 1.025 | .05 | .2 |
| Coherent ψ | 1 | 1/6 | 2/3 |
| Phase erased | 1.0625 | .125 | .5 |
| X | 1.1 | .1 | .4 |
| Y | 1.025 | .15 | .6 |

Here c is the endpoint gain. Use the first row alone as calibration. For ψ, a single fixed computational basis instead gives c=1.025 and misses Σ by 1/60. On the first row dropping the read gives c=1.1 and Σ=0. Replacing the colour by a blank gives c=1 and Σ=1/15. At absolute error ε per raw hit or repeat and exact reference, the Σ error is at most 48ε and the E′/4 error at most 3ε. At .0001 per probability these budgets resolve the single-basis failure.

### Why one quarter?

Within the same survey suppose only that c−1=λ(b−1). Then Σ=E′/4+(1/4−λ)S′. The two independent directions above force λ=1/4 to remove pressure, even allowing a free energy conversion. **This is the largest possible retention on the random odd pair after a sharp local read.** At 291 allow any local re-preparation τⱼ after reading the rank-one projector Pⱼ, without correlated memory or control of other sites. The averaged channel has matrix-space trace t=mean over bases of Σⱼ tr(Pⱼτⱼ) ≤ 3. On the rotation-invariant pair the traceless change is proportional to swap minus I/3. Contracting swap against its image under Φ⊗identity gives t−1, compared to 8 without intervention. Thus λ=(t−1)/8≤1/4 there. Equality forces every τⱼ=Pⱼ. Repeatability realizes that bound. The four bases extend it to non-isotropic inputs. This extremum concerns the stated sharp readers, with attenuation uniform across launches needed for the scalar λ argument.

### Match V exactly and check the disturbance

Choose the all-equal word, ψ and reference with unreported probabilities u, t, 1−u−t, where

    u=8(1−a⁻²),     t=2u+4(a−1),      1≤a≤1.01.

This gives c=a⁻² and exactly V=1. At a=1.01 the measured reverse gains are (.98029605,1.01,1.01), the area ratio is .98029605 and the entropy change is −.110743 nats. The linear term toward that endpoint is +.00231049 nats. The finite [entropy bound](three_gains.md#a-finite-inequality-for-every-stationary-comparison-with-v--1) still holds. In its proof replace k by 4k in the relative-entropy lower bound only, increasing it. Along the curve per unit a at one, E′=8, S′=−16/3, A′=−2 and H′=ln(2)/3.

On separate copies omit every tag, keep the extra read, and measure the two active repeats just before the next A. Since 291 waits through B, Φ commutes with B. The unmarked sweep restores the preparation. Hence the outer odd change is −3(o−1/3)/4 and the inner change is zero. The next [exchange action derivative](stress_balance.md) changes by −3π(o−1/3)/8 radians. On the finite matched trial the outer odd rate rises by .0394079. The instrument has altered its own subsequent material reading.

## 2b · Remaining interpretation

The [spatial test](gain_stress.md) would require L² times the kernel mean of the spatial scalar curvature derivative to equal 30Σ. The centre passes the proportionality test for every stationary direction if its local energy represents that mean. The same survey fails on the two larger proposed regions. For X less Y, Σ=−.05 whereas the rest moments rise by 2.4 and 32.4. Those comparisons require a common calibration across the two preparations and control of the geometric remainder.

The exact result concerns a repeatable colour record with measurable back action. A survey intended to measure proper area and volume still needs independent evidence that its gains measure geometry of the **undisturbed** material. Proper regions, the physical stress calibration, observer directions and the coupling in [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.marked_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_marked_volume"
~~~
