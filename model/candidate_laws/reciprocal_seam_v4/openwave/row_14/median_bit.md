# Which signs need an occupancy report?

**2a · On the neutral release at write 11, electric reports alone certify
a negative two-link shell and a positive four-link shell. Even the complete
history of electric readings can miss a reversal at the centre.** One
adaptively chosen binary occupancy answer suffices for the whole profile.

[Simulated frequencies and bounds](median_bit.json) · [Replay](median_bit.py) ·
[Checks](test_median_bit.py)

Use the [two released nines](../row_15/released_order.md), Level 202,
radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The archive supplies contacts and priorities. Keep the supplied lowest
held line, isolation and companion at 1557806145. The ten holders from
1557806147 to 1557806862 count local continuing records including waits.
Stop fresh copies after 11 or 20 writes, with no intervening observation.
Use all attempts. Both appointments were chosen after inspecting profiles.

## One answer on a split record

Take differences of adjacent electric cuts. Two seats on N and three on P
read zero. Exactly one of them is vacant. With seats numbered 0 to 9 the
[occupied median](mobile_charge.md) is 5 if the vacancy is on the left
(0 to 4), otherwise 4. If both halves have zero readings, one half has a
single zero seat. Ask that holder whether it is vacant, in a tie using the
left. If only one half has zeros the answer is already known. Skip the
query whenever both predictions coincide for the requested report. This
uses a stopped copy on which occupancy remains available after comparing
charges. All these terminal questions commute.

In every charge layout choose the same amplitudes over the k possible
vacancy ranks. Compare first rank alone with its reflection, last alone
on N and (−1,2,2)/3 on P. These are separate supplied preparations.
Read the centre by colour frequency divided by three minus lower frequency.

| Write 11, means in e | First | Reflected | Guessing uniformly among zeros on either | Fraction needing the bit for centre |
|---|---:|---:|---:|---:|
| N | +.009004 | −.007891 | +.000557 | .236926 |
| P | −.030966 | +.104552 | +.075517 | .668478 |

For the uniform guess the holder averages the two candidate readings
weighted by the fractions of zeros on each side. This rule is exact on
the separate uniform **amplitude** control. To see the limit of any such
rule let Π project onto that uniform rank in every charge layout. A swap
maps vacancy ranks by a permutation. Its colour matrix is independent
of the rank. Electric cuts are constant across those ranks. Hence 2Π−I
commutes with every layer and every charge projector. It carries the first
launch to the reflected launch, so even adaptive sequences of these
questions with charge-only Lüders updates give identical word probabilities
by commuting the reflection through each branch. This covers no operation
that individually marks an upper or a vacancy. Zero extra answers fail
even for the sign. The one-bit minimum concerns the worst case with
the signed cuts already available.

## A charge-only bound and a second appointment

On each terminal charge word take the smaller and larger shell readings
over all compatible vacancy sites. Average these scores directly. At 11
on N the upper score at two links is below −.0304 e and the lower score
at four links above +.157 e, for **any** common rank input. Even adversarial
reassignment of the vacancy after seeing the charges preserves these signs.

To check uniformity over rank inputs, propagate each launch column to the
stop, giving V. The extreme means of any score f are the smallest and
largest eigenvalues of V† diag(f) V, repeating f across the five colour
directions. For the actual one-bit measurement at 20 the central means
are above +.0048 e on N and +.065 e on P. N at two links is below −.189 e.
Both four-link means exceed +.260 e. This change of appointment tests
the release separately from the [long-window means](../row_15/released_order.md).

Divide receipt scores and probabilities by 10⁸. An absolute error of .003 e
per measured mean suffices for the signed comparisons above, excluding the
uniform guess. These are required precisions. The [held preparation
allowance](../row_15/released_order.md#resolution-and-scope) changes a
two-seat score by less than .000002 e by the operator norm bound. The
numerical replay has no formal floating-point enclosure. Link distance,
the occupied median and the supplied preparation matter. This test leaves
the rest-mass ordering open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.median_bit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_median_bit"
~~~
