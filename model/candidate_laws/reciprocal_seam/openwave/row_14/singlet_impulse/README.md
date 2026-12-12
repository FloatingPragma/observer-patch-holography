# Does the signed group carry the impulse?

The neutral group has **+0.321825 e within one step** of its load centroid. The next shells contain enough negative charge to reverse the enclosed sign. Positive charge farther out reverses the expected long-wavelength response. The twelve-holder preparations also give a larger apparent inertia for the neutral group. Including a neutral spectator in the impulse reverses that order while preserving every electric reading and the unperturbed energy distribution. These conclusions concern the two [OW-13 preparations with measured fragment thresholds](../../row_13/fragment_threshold/README.md).

[Design and prior evidence](DESIGN.md) · [Calculation](read.py) · [Readings](readings.json) · [Scalar proofs](Centres.lean) · [Controls](test_read.py)

## One comparison chamber

In release `20261203-electric-seams-v1` the Level 202 radius-7,904 manifest has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Follow the surveyed target in reverse from 1557806466 to 1557806850. Two further enrolled links reach 1557806862 and 1557806863. Each end of a link can check the other's opposite reading. Repeated copies use the same frozen OW-13 singlet amplitudes. These are computed readings on commissioned preparations. The archive supplies the wiring.

The holders call one link a step, take the left exterior reading as zero, and reconstruct charge from the difference between consecutive signed readings. The internal energy is the sum of odd-exchange projectors plus the eleven squared prefix readings in thirds divided by 18. Full exchanges write the corresponding signed current. The closed reference contacts carry electric work and have no exchange exposure. The hand is a neutral upper and a vacancy with flip probability sin²(t/2) on the first half period. Both the relative rate of these two energy meters and the parked face step are supplied settings.

| What the holders include | Neutral | Positive | Neutral minus positive |
| --- | ---: | ---: | ---: |
| Twelve sites, internal only | 1.490954 | 1.438661 | +0.052293 |
| Include one closing link | 1.490954 | 1.938661 | −0.447707 |
| Include two closing links | 1.490954 | 2.438661 | −0.947707 |

The first row compares six colours and two lower stocks against six colours and one lower. Each remaining row holds the same total inventory in both arms. The outside receiver holds the missing lower on the positive arm, a vacancy on the neutral arm. The positive cut carries three thirds until that receiver. Each link costs 9/18. [The exact inequality](Centres.lean) excludes a positive chamber release at every positive integer closing length on this meter. This comparison includes the return and its interaction. Assigning the internal difference to rest masses would need an independent energy reference for the missing stock.

## Signed readings on that group

Use the load centroid X on each trial. At wavenumber k compare the cut sum F(k) = Σ qⱼ cos[k(j−X)] with qⱼ in elementary units. Uniform neutrality gives zero. A [control](test_read.py) with the same inventory puts the two lowers outside a compact positive group, giving a negative signed second moment M₂ = −F″(0). Reversing that ordering reverses M₂. The table gives expectations on the neutral preparation. The joint event uses the [three charges and three odd pairs](../../row_13/fragment_threshold/JOINT.md) on the same trial, with probability 0.099611. The cuts commute with these tags. The energy is measured on separate copies.

| Trial selection | Enclosed at 1 | At 2 | At 4 | At 6 | At 7 | F(π/12) | M₂ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All | +0.3218 | +0.4327 | −0.4270 | −0.0203 | 0 | −0.1168 | +5.0361 |
| Joint event | +0.3346 | +0.2965 | −0.2725 | −0.0137 | 0 | −0.0552 | +2.5512 |

**Changing the relative weights of the two species cannot repair this sign.** On a neutral trial write C for the mean position of the six colours and L for that of the two lowers. The measured dipole is 2(C−L). For any centre x between C and L, even chosen separately on each trial,

    M₂(x) − M₂(C) = 4(C−x)(C−L) ≥ 0.

The [bound](Centres.lean) was added after inspecting the three prescribed centres. M₂(C) averages **+4.327851** on all trials and **+1.316259** conditional on the joint event. The fixed guide midpoint gives +4.985982 and +2.372806. The bound survives the [OW-13 energy filter and exposure through 1,000 units](../../row_13/fragment_threshold/native-rays.json). The trace distance is below 2.8 × 10⁻⁸. The moment and the moment times the joint indicator lie between −242 and +242, so either unconditional mean changes by at most 484 times that distance. The smaller unnormalized joint mean exceeds 0.13. This statement holds on this straight path ruler. Another geometry or a centre outside that interval needs its own comparison.

## Where the impulse work goes

Apply exp(ipX) to the same real preparation ψ. For N counted stocks, only exchanges moving one counted stock through an uncounted one change X, by ±1/N. Let A be half the sum of the corresponding directed swap overlaps. Thus the mean work is A(1−cos(p/N)) and the instantaneous velocity from i[H,X] is A sin(p/N)/N. The [receipt](readings.json) includes p = π/2. A single link's coefficient can be read from the change in odd-exchange probability at that link. The electric energy commutes with X.

| Stocks receiving the kick | Neutral velocity slope | Positive velocity slope |
| --- | ---: | ---: |
| All occupied | 0.04034746 | 0.05445979 |
| Six colours | 0.08474822 | 0.07879278 |
| Eight in both arms, adding one upper to the positive core | 0.04034746 | 0.03951355 |

A neutral upper spread coherently over the five positive-arm vacancies gives five equal copies per original placement. Erasing that upper commutes with every swap and preserves prefix readings and the three tags. Thus the lift preserves the entire energy distribution. On an occupied to empty contact four of five branches move a counted stock. On an empty pair either placement of the upper contributes. Consequently the lifted amplitude is (4A + mean number of adjacent empty pairs)/5. The [direct test](test_read.py) enumerates all 27,720 lifted placements. The inverse slope ratio changes from 1.34977 to 0.97933. This control deliberately changes what the impulse counts.

For an additional check put Y = X−〈X〉 and μ = 〈H〉. The centred derivative of the preparation is iYψ. Expanding the energy to second order gives

    W = 〈Yψ,(H−μ)Yψ〉 = A/(2N²) + Re〈Y²ψ,(H−μ)ψ〉.

The last term is bounded by the squared maximum displacement times the [certified energy deviation](../../row_13/fragment_threshold/native-rays.json). Below the matched fragment floor the contribution to W is at most (T−μ) Var(X), taking T as the certified **upper** endpoint of that floor. [Subtracting](Centres.lean) leaves at least **73.4066% neutral and 72.1997% positive** of the load impulse's net first moment at or above the respective breakup energies. For the six-colour kick the bounds are 84.6987% and 80.3135%. These are energy-weighted bounds. Excited intact modes may contribute there. No breakup probability follows. Inferring rest masses requires isolating the translational response of the same identified composite on a physical ruler and clock.

## Replay

From the research repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.singlet_impulse
python3 -B -m "$m.read"
python3 -B -m unittest -v "$m.test_read"
(cd Lean && lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_14/singlet_impulse/Centres.lean)
~~~

To recheck both enrolled paths and the connecting link, append `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"` to the first Python command. The decision signs and energy bounds use rational arithmetic. Finite trigonometric readings are floating-point examples.
