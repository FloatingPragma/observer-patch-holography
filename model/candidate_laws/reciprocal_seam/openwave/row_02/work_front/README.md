# Can a travelling change in field work carry the negative charge?

**A signed work signal reaches two receivers. Its calibrated charge change is zero at both.** Delivering a lower weak single to the first receiver changes the same reading by −3 electric thirds, even with the signal present. This is a simulated follow-up to the [Level 202 two-turn flight](../../row_28/record_ball/capacitor/beam/flight/README.md) on 38077–38078, shot 0. The launches and terminal tests are booked. The intervening field travels freely.

[Exact receipts](readings.json) · [Replay](measure.py) · [Independent checks](test_measure.py) · [Field energy calibration](../closed_field_work/README.md)

## Three visits on separate copies

Short names omit 136010. Start each copy with the same [charged preparation](../../row_28/record_ball/capacitor/beam/README.md), including the recorded electric opening and all setup writes. Supply zero opening magnetic mean. Sender 3643 either leaves the preparation alone or makes two signed counts of closed turns. Each turn restores every material owner. At release start counting free comparisons on each receiver's continuing record under [c2–c6](../../../SPEC.md#declared-construction). Opposite local turns on clock copies before launch isolate the hand by half-difference. The hand at 3510 reads 1 and 4/13. At 3636 it reads 1, 2/9 and −170/243 through count two. Marks are separable at absolute error 1/1000. All bookings park the field.

At 3510 a neutral upper stock faces three colour stocks. At 3636 first exchange with 3639 to obtain the same arrangement. Do this on both arms after the wait. On one fresh copy per visitor, exchange the upper with just one of its neighbours. Each writes +1 outward. Read the field energy after that visitor minus the energy immediately before it. Negative work means the field gave up energy. Keep every contact and compare in ascending peer order.

| Receiver and count | Peers | Work with turns (−3, 3) minus work on the blank |
|---|---|---|
| 3510 at 0 | 3511, 3516, 3641 | 0, 0, 0 |
| 3510 at 1 | same | 1/156, −1/144, 1/1872 |
| 3636 at 1 | 3592, 3639, 3668 | 0, 0, 0 |
| 3636 at 2 | same | 1/648, 1/162, −5/648 |

At 3636 count two the three visitor costs are **43/972, −43/1944, 11/1944** against **83/1944, −55/1944, 13/972**. Staging costs 43/1944 against 55/1944. The second visitor undoes the staging exactly. Including that overhead in each of the three prices would falsely report a change of −1/3 of an electric third. The [receipt](readings.json) includes the charges, work and staging for all nine settings as exact means. The supplied quadrature calibration gives no sampling uncertainty estimate.

## What the work meter can distinguish

Use the conserved field energy in thirds with face areas A, oriented face boundaries C and action unit 18. A sharp visitor issues a known nonzero electric write d on outward contact s. In a single preparation the before and after covariances cancel under this translation. Expanding the quadratic gives

    H = (EᵀE + BᵀAB − BᵀCᵀE/3) / 36
    36 Wₛ = d² + 2d Xₛ                  X = E − CB/6.

The replay takes the energy differences directly. A separate calculation reconstructs X from the midpoint of successive electric means, adding any final staging write. Indeed Eₙ − Eₙ₋₁ = CBₙ/3 before staging. At first arrival the matched change in X is half the electric change. Dropping the magnetic term doubles that signal.

**Charged control.** After the launch or blank, exchange 3643–3641, 3641–3510, 3643–3641 before release. This restores 3641 and puts the negative single at 3510. Each fresh visitor now writes +4. The three work differences due to the pulse alone are four times the upper's. Calibrating each visit by Xₛ = (36 Wₛ/d − d)/2, the sum changes from −1 to −4 with the delivery, at both counts, with either launch. The inherited opening has a reference offset. The measured change is −3, one negative unit. This booked control supplies no free motion of that charge.

**Every native cut.** Let D take outward sums. Each face closes, so DC = 0 and DX = DE. For a region indicator r write g = Dᵀr. A common virtual outward electric write d on its entire boundary would cost

    36 [H(E + dg,B) − H(E,B)] = d² ‖g‖² + 2d rᵀDE.

This identity follows by expansion because Cᵀg = 0. The simultaneous write is an algebraic check. Separate calibrated visits suffice wherever each outward gain is nonzero on matched copies. For any common opening reference, the [charge equation](../../../SPEC.md#electric-seams) makes the change in that signed sum equal the enclosed charge change. Any added free pulse with zero initial divergence keeps it zero.

The same cancellation applies to **any common extra field pulse** (u,v) on the two copies compared for work. It changes X by u − Cv/6, so its only effect on the cut price is 2d rᵀDu/36. This vanishes for a source-free addition with Du = 0. An uneven electric probe p can instead see circulation through pᵀX. A localized work response or a sum of unsigned magnitudes can move. Neither supplies a negative unit on this meter. These tests leave the rest energy and the electron assignment open.

## Coverage and replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [97 additional addressed rows](extra.json) extend the original 191 to 288 and close 67 faces. The earlier chart suffices for pulse differences. The full visitor costs at 3636 also depend on the opening background one layer farther out. The replay checks both faces of every receiving contact and both faces of every edge in those faces. This covers all contributions through two comparisons. More distant energy terms cancel within each instantaneous visitor bill. No energy of the whole sphere is inferred.

Run from RER. Omit `--full` for the frozen rows alone.

~~~sh
r=model.candidate_laws.reciprocal_seam.openwave.row_02.work_front
python3 -B -m "$r.measure" --full
python3 -B -m pytest -q --pyargs "$r.test_measure"
~~~
