# Can a returning colour tell how long 291 waited?

**290 can read a relative phase on the waiting colour.** An extra signed setting at 291 changes a return comparison by .017207 on the reference. The unaltered release gives zero for that comparison. Calling one wait longer without changing any operation leaves every hit rate unchanged.

[Calculation](wait_loops.py) · [Frequencies](wait_loops.json) · [Checks](test_wait_loops.py) · [Two clock calibrations](clock_closure.md)

## 2a · One closed path in three visits

Reuse the [Level 4 bridges](../row_26/shared_relays.md) on 291–290–481–483–480. The receipt includes the chart and manifest digest of release `20261203-electric-seams-v1`. Number the holders from 0. Keep both A contacts 01,23 and both B contacts 12,34. These are simulated copies with a fixed exterior. Supply launch alignment, single-site addressing, calibrated analysis and continuing records including waits. No routing decision depends on an earlier answer.

* At launch 290 gives one [native port](port_pulse.md) a phase of +π/6 or −π/6. Run A. At count 1 test that transported ray on 291 on separate copies.
* In the return trial leave both paths coherent. During B, 291 waits while 290 meets 481. After B let 291 apply a scan phase jπ/6 to the same ray, j = 0,+1,−1. Run A again. At count 3, 290 tests the ray.
* For each j take the hit rate on negative launch minus that on positive launch, Rⱼ. Keep every trial. In the control, insert an extra +π/6 at 291 immediately **before** B. The two settings commute through B.

For an independent calibration use four unpulsed [colour repeats](../row_26/live_source.md) at 290, each on a fresh copy. Take a across the first A. Take w, m, e across B after ordinary A, an unread parity test on 01 before A, or a booked full exchange replacing that first 01 turn. Keep 23 live throughout, as in the [two additional settings](../row_26/lapse_action.md). Set

    F = 2a − 4/3,     H = w + m − e − 2/3.

Suppose the only possible extra action during the wait is a common deterministic phase δ on that ray relative to its complement. It leaves the four calibration rates unchanged. The count-one contrast is F and the entire return prediction is

    Rⱼ = F/4 + H [cos(δ + jπ/6) − 1/2].
    X = R₀ − F/4 + H/2 = H cos δ,      Y = R₋ − R₊ = H sin δ.

The data use launch order +,− and scan order 0,+,− in units of 10⁻¹¹. No return enters F or H.

| Preparation | F | H | Ordinary R₀ | Y with extra pulse |
|---|---:|---:|---:|---:|
| Reference | .054729 | .034414 | .030889 | .017207 |
| One percent toward uniform | .054310 | .034134 | .030644 | .017067 |
| Uniform in common plane | .012821 | .006410 | .006410 | .003205 |
| [All triple branches](../row_26/edge_calibration.md) | .048194 | .031028 | .027562 | .015514 |
| Completely mixed on five holders | 0 | 0 | 0 | 0 |

Ordinary Y vanishes. With the extra pulse the positive scan always gives R₊ = F/4, independently of H. The blank returns 1/3 on every arm and cannot resolve a phase.

## Why the calibration works

Absorb the first 23 turn into the input before reducing to 012. The B turn on 34 and last 23 turn drop out of this local comparison. Let S and T exchange 01 and 12, and U,V be their turns (I+iS)/(1+i), (I+iT)/(1+i). Electric phases are common to these equal charges. Write P,Q for the aligned ray projectors on 0,1. Pull the final hit back to the wait and expand its phase dependence,

    D = V† U† Q U V,    C = [P,[P,D]],    J = i[D,P],
    exp(−iφP) D exp(iφP) = D − C + C cos φ + J sin φ.

The launch difference acting on an effect E gives L(E) = i[Q,U† E U]. Each repeat reads (5 + mean swap)/8. Thus the operators giving 24F and 24H are

    f = 6S − 2I,     h = 3[U† T U + (T − S T S)/2] − I.

On any input invariant under common colour rotations the means of 96L(P), 96L(C), 96L(J), 96L(D−C) are those of 4f, 4h, 0, f−2h. The test checks the trace of each difference against all six permutations using exact dyadic entries. These span the invariant triple operators by Schur–Weyl duality. L(J) itself is nonzero, so the restriction matters. No assumption of repeated stationarity is needed for these three visits.

## 2b · Which clocks could hide here?

With total error .000010001 per measured probability including rounding, errors in F,H,X,Y are bounded by 2,3,4,4 times that amount. At both reference and one percent, H exceeds .034 and the ordinary return bounds the distance of δ to a whole turn by .0012 radians. This assumes the same ray, input and calibrated operations with no other phase drift.

As a conditional test, suppose an independent oscillator turns this very ray by δ(t) = ωτ(t) on the wait, with fixed proper frequency and no free phase offset. Consider the [active unit](clock_closure.md) proportional to 1/s(t), with p = 3−4a and s = log[(1−p)/(2p)]. A wait scaling with that unit gives

    1.0079 < τ(.01)/τ(0) = s(0)/s(.01) < 1.0097

including repeat errors. If the baseline hides k whole turns with 1 ≤ |k| ≤ 100, the change from those turns alone is at least 2π min(.0079, 1−100×.0097) > .049 radians from any whole turn. Combined phase uncertainty is below .0025. This excludes that scaling oscillator. A fixed wait with an integer number of turns passes. Zero frequency passes either assignment. Larger aliases are outside this two-setting bound. In the exact simulated family ordinary X = H > 0 and Y = 0 between these preparations by linearity in the forgotten mixture. A continuous phase law matching the entire family must stay at one integer number of turns.

**The registered wait acts as the identity on this colour.** It supplies no independent proper frequency. Reassigning a duration label to that wait changes neither the operation nor any later choice made from the same records. Induction gives identical probabilities for every finite loop or adaptive sequence built from these same record-indexed operations. A scalar common to both interfering alternatives also drops out. The control detects a relative phase if applied. Proper clock calibration, light propagation and gravitational bending remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.wait_loops"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_wait_loops"
~~~
