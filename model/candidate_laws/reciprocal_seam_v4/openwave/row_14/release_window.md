# What does one resolved spread tell the supplier?

**Three occupied seats and the signed change of one store distinguish N from P on every accepted report.** The same spread raises the orientation-averaged internal electric price on N by at least four rungs and lowers it on P by at least one. The actual switch payment can have another sign.

[Receipt](release_window.json) · [Calculation](release_window.py) · [Independent replay](test_release_window.py)

The [charge profile review](mobile_review.md) gives the positive centre and negative shell behind the partial assessment. This spread tests a different observation.

## 2a · Who reads which record

Use both [original two-line releases and the paid opening](../row_13/single_extension.md) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Keep the exterior, parked companion and all reciprocal writes. Count continuing records including waits. At G14 retain the [right even tag](../row_13/gap_witness.md) as one yes bit. Require six stocks on the left, empty 222…250, two even positives C and one weak W on the right. Accept either right charge, −1 or +2 in thirds. The three right members must be on 353…355. W is a lower on N, upper on P. Keep the input label, boundary field and weak seat hidden from the reader.

On yes use the [conserving supplier](../row_13/spread_bank.md#how-the-instrument-pays) only on links 351…356 with **one sharp initial level 600**. Supply the required nonnegative levels, compensated phases and alignment. Keep all other payments separate. Do not read the store in flight. At G21 ask observers 1557804404, 1557804374 and 1557804371 at 351,354,357 respectively for occupancy, including a neutral upper as occupied. On three yes answers read the store loss in rungs of 1/108 radian per record. At both G stops this panel has only electric prices.

| Input | Allowed losses | Hits per million initial attempts above |
|---|---|---:|
| N | 0, 8, 24, 32 | 1,796 |
| P | −7, −6, −4, −3, 2 | 606 |

A loss error strictly below one rung preserves the distinction given correct tag and occupancy answers. The bounds count all initial trials including refused tags. They allow mixtures and coherent sums on each low pair. No achieved resolution is assumed. The supplier calibration and the opening are supplied.

## 1 · Why the support separates

On 351…357, the six consecutive links first act at C,A,B,A,B,C. The two ends require two outward transfers each. At A15 the left member must move, and the two remaining members can exchange. At B16 the centre must stay at 354. The right member moves at B16 and both ends move at C17. No later turn touches this support through G21. Thus the weak rank at left is fixed there, while middle and right can interchange.

In weak-seat order left, middle, right, the initial electric sums are (7,7,15) N and (13,10,9) P. The accepted sums are (15,15,39) and (15,6,3). The bank loss is final minus initial on each compatible pair. Equal prices may interfere. With a sharp bank, distinct initial prices finish at distinct bank levels for the same layout. Only the listed differences occur.

For entering field e=1 N or −2 P and charges (a,m,b) after the internal turn, set g=π/4, h²=g²+(d/216)² and p(d)=(g sin(h)/h)². The acceptance effect is a unitary conjugate of a diagonal with entries

    p((e+a)²−e²)² p(b²)² [1−p((e+a+m)²−(e+a)²)].

The first two factors select the outward transfers and the last the central stay. Left transfer and internal turn commute. Distinct weak ranks at the end are orthogonal. The minimum exceeds .031213899 N and .031245339 P by interval arithmetic. This bound survives dephasing between distinct incoming prices and any spectator correlations. Multiply by the [tag floors](../row_13/gap_witness.json), using the smaller eigenvalue of the four-pilot reconstruction less its .00000004 allowance. The tests replay every weak column including all 84 reachable input-output pairs.

**Why ask the centre?** With both ends occupied, C at 351 and 357 and W at 353 can give loss −3 on either input, starting CCW. More generally all 94 reachable occupancy answer patterns on zero, one or two of the seven sites allow at least one common loss. A path is unique for fixed input and output orders since each link acts once, unequal stock swaps change its prefix counts and equal C turns preserve the even pair. Thus three is minimal for an occupancy condition on which **every** loss identifies the class over arbitrary weak inputs. Selected losses alone can still be decisive.

## Which energy changes?

With R the six-cut sum and Q the right charge in thirds, the [reversed comparison](../row_13/relative_opening.md) gives

    I = [R + R(reversed) − 6Q²]/2 = −Σᵢ<ⱼ qᵢqⱼ |xᵢ−xⱼ|.

The right boundary field is zero. A separate detector can take the two readings and restore the panel. Initially I lies in [4,8] N or [−2,−1] P. The accepted positions give [12,24] N or [−6,−3] P. These disjoint ranges need no assignment of a hidden initial weak seat. On N the allowed CCW to CWC transition raises I by four at zero debit. On P, WCC to WCC lowers I by two while **costing two**.

Neither comparison orders rest masses. An additive reference proportional to the conserved right charge shifts the two isolated price origins differently while cancelling from both differences and contributing only an overall phase on each separate flight. This is an ambiguity of inference from these records. It changes no registered turn. The paid separation from the other six, release preparation, maximum borrowing, persistence and a common physical rest calibration remain separate issues.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$m.release_window"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_release_window"
~~~
