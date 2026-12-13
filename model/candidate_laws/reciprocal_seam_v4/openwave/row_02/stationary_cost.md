# A stationary internal transition on one enrolled contact

**An isolated pair can measure an excitation energy above its lowest mode.** The sharp launch carries .744835 to .744837 radians per count above that mode in the first setting. The complete stationary transition costs 1.573004 to 1.573007 radians per count. Both numbers refer to one occupied link with the same constituents on both sides of the comparison. They do not assign an absolute mass to its charge.

[Count records](stationary_cost.json) · [Decoder](stationary_cost.py) · [Direct checks](test_stationary_cost.py) · [Both contacts active](launch_floor.md)

## What is isolated?

Use [footprint 79044327023612](../slice202/follow.md) on the [extended Level 202 slice](../slice202/long_13952.md), release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. A = 1442341204 has the negative lower. H = 1442341236 has its neutral partner. B = 1442341207 is vacant. The A–B contact has priority 33 before A–H at 34. The actual booking and inverse record opposite electric changes of magnitude three thirds and their reset.

For this simulation enrol **only A–B** on fresh copies with H and the compensating exterior fixed. Supply the outward field f at A when it has the lower. It becomes f+3 when B has it. The archive records the change. The absolute reference is supplied. Both holders commit a continuing record per comparison. The first visit agrees with the full triple. At the second comparison the full triple visits A–H. This isolated service instead repeats A–B. The result belongs to the isolated experiment.

## Three ordinary rates weigh the preparation

Start at A. On separate copies count B's negative reports after one and two contacts, p₁ and p₂. On another copy after one contact read the probability o of an odd whole exchange, including both electric writes. No intermediate position mark is kept. In the two allowed placements use the [registered rule](../../SPEC.md#the-local-comparison) with X the whole exchange and Z the sign of A versus B. Up to a scalar,

    H = −gX − dZ,       d = (6f+9)χ/2,       w² = g²+d².

Squaring gives w²I. Hence pₙ = (g sin(nw)/w)², and o = 1/2 − (d/g)p₁. Assume g > 0 and 0 < w < π/2. Then

    Δ = 2 acos √(p₂/(4p₁)),    r = (1/2−o)/p₁,
    P(high | sharp A) = (1 − r/√(1+r²))/2,
    mean energy above the minimum = Δ P(high | sharp A) = w−d.

The decoder needs neither g nor χ numerically. The last line is the mean excitation content of a specific launch. It cannot be interpreted as the work needed to prepare the apparatus. A charge-independent phase or a common price per stock drops out. Reversing d leaves the two transfers alone unchanged and reverses the odd contrast. This is why the third comparison matters.

| f | p₁ | p₂ | Stationary gap Δ | Sharp mean above minimum |
|---:|---:|---:|---:|---:|
| 0 | .499698 | .997189 | 1.5730045–1.5730062 | .7448351–.7448369 |
| −1 | .499966 | .999687 | 1.5710411–1.5710428 | .7716313–.7716330 |

Energy differences here are in radians per continuing count. On the [declared clock](slow_release.md#what-the-clock-converts) the two gaps would be about 1.92 × 10²⁸ eV. They cannot be identified with a 511 keV electron. Leaving a copy of the intermediate position changes p₂ to 2p₁(1−p₁), near .5. Keeping both contacts active also gives a second B frequency below .501. From the first two isolated stops the calculated seventeenth probabilities lie in .517308–.517325 and .501922–.501939. Both pass.

## An independent observable comparison

Supply the low and high stationary preparations of the isolated link. On separate copies at counts 0 and 37 measure the odd probability O and the negative frequency b at B. With [holder 40's calibration](one_calibration.md) and positive electric coefficient, the observed difference

    2g (O_high−O_low) + 2d (b_high−b_low)

returns the same splitting within the reported errors. This is the generator comparison on an unchanged active contact. The two terms are the exchange and electric contributions. For either mode take s = +1 for low and −1 for high. Its population is

    [1+s (g(1−2O) + d(1−2b))/w]/2.

This follows from the two spectral projectors and holds for mixed inputs. The measured bounds exceed .999999 for both preparations. The projectors commute with every repeat of this one service, so these populations persist at all counts under the stated isolation. No result about stability after opening a neighbouring contact follows.

## Check against a different apparatus

On [Mario's Level 1 end pairs](PAIR.md) with manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` the field differences have the same magnitude at compensating colour split k = −f. The isolated low mode has O_low = (1−g/w)/2. Thus 2 Δ O_low = 2(w−g) predicts the end correction after removing the intervening field price. For the exact preparation this identity is independent of any adjustment to the second experiment.

| f | From the isolated mode | From the 1-link and 4-link phase readings |
|---|---:|---:|
| 0 | .00220809–.00220979 | .00220629–.00221137 |
| −1 | .00024474–.00024644 | .00024276–.00024784 |

The intervals agree for each split. Interchanging them fails. The identity assumes the specified mode preparations, the same coupling and the [charged-pair phase branch](PAIR.md#separate-the-field-from-the-local-comparison). For general imperfect preparations one must propagate preparation error too.

## Precision

Each new binary count uses 2⁴⁶ simulated trials. The allowance in the receipt covers up to 128 binary frequencies simultaneously at 99% under that sampling model. The separately stored charge calibration and pair banks have their own 99% allowances. A union bound gives at least 97% jointly. These are synthetic counts under ideal preparation. No natural repeat sample is claimed. The prediction at 17 uses p₁ sin²(17w)/sin²w. The derivative of this ratio without p₁ is below 39 in magnitude where sin²w > .49. The reader adds 10⁻¹⁰ numerical padding to the propagated endpoints.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
python -B -W error -m "$p.stationary_cost" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_stationary_cost"
~~~
