# Can the companion's measured work close the mass difference?

**The last holder predicts a decrease of .114895 at switch-on and an
increase of .043781 in net work, each N minus P.** Adding either to the
held gap misses both conditional mass targets. The actual four-count
duration comparison misses them at all 30 tested starts. A chosen lottery
of starts can match either nominal value within the stated errors.

[Calculation](rest_binding.py) · [Gaps and controls](rest_binding.json) ·
[Independent checks](test_rest_binding.py)

## 2a · What the last contact costs

Take the [held singlet lines](nine_meter.md) of the ten holders from
1557806147 to 1557806862, Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups with zero exterior and parked faces.
Count A,B,C,D including waits. Keep all field terms. After a held sweep,
call the next A count 0. Restore the last exchange, edge 8, at C (count
2 to 3), then leave all contacts enabled. N and P identify the launches.
The first nine can change charge at C.

On separate copies ask 1557806862 for its charge just after C. Let pₓ be
the [all-attempt frequencies](nine_native.md) in thirds x=1,0,−3. Its
initial charge is −Q with Q=0 on N and 3 on P. For g=π/4 compute

    wₓ² = g² + [(x²−Q²)/216]²
    X = g Σ_{x≠−Q} pₓ / (g sin wₓ / wₓ)²
    W = (p₁ + 9p₋₃ − Q²)/108.

Each unlike report requires a transfer from 1557806850. Dividing by
its conditional probability recovers the initial unlike weight. The
companion is sharp and each like pair identical, so the odd rate is
half this weight. X is the extra mean generator price at switch-on.
The joint turn preserves the sum of field and exchange prices. Removing
exchange at D returns X−W. Through the next A only cut 8 changes its
mean contribution compared with the held run. Thus W is also the change
of A's mean generator between counts 0 and 4, the [net switch work](../row_13/steady_pair.md)
in the active accounting. No independent battery is measured.

| Launch | Switch-on X | Net W |
|---|---:|---:|
| N | .667632 | +.006513 |
| P | .782527 | −.037268 |

## Four windows on the same release

Price a visit on fresh stopped copies by the squared cuts divided by
108 and the active odd rates times π/2. No report intervenes during
travel. Let G=.189704 be the held four-count N−P price in radians.
For j=0,1,2,3 visits **after** C in that window, the gap is

    G + ΔX + j ΔW + [j=3] ΔB,

where Δ means N minus P. Through D and A all other active exchanges
commute with the restored local turn. At the next B only exchange 7
can have a changed odd rate. Its count-5 versus count-1 change times
π/2 gives ΔB=−.041712 after differencing the arms. The four predictions
are .074810, .118591, .162371, .164440. They agree with the independent
[full visit sums](nine_balance.json) within 10⁻⁸ using the preceding
held D for the first start. Delaying by any whole number of **held**
sweeps preserves these predictions because each input is a line.
G+ΔW=.233485 is a separate proposed net-work correction.

## 2a · The comparison with a rest standard

Use the [neutral mass balance](mass_ratios.md) with the
[2022 CODATA](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
one-standard-uncertainty rectangle. Let Cₘ=(n/p−1)(p/e) in mass ratios.
Require a common offset, no further differential binding and the same
elapsed time per count. The target is (Cₘ−1)E+U. Here **both** companions
use the [independent six-holder](../row_02/three_cells.md) short-branch
readings, lower E and upper U, with U below .000425 per four counts.
The level, clock transfer, rest interpretation and additivity matter.

| Lower field | Required gap | Closest start among −1 through 28 | Remaining discrepancy above |
|---|---:|---:|---:|
| −1 | .0765729 to .0770029 | −1 | .00142 |
| 0 | .2297124 to .2301389 | 7 | .01041 |

The separate G+ΔW hypothesis would require U above .00343 even on
field 0. With a freely priced upper this latter exclusion fails.
The table uses .00034 total error per price difference. At .00001
absolute error in each odd rate and each mean square in thirds squared,
the direct sum costs at most 2(.00001)(9π/2+36/108). For the local
prediction allow .0002 on G. Transfer probabilities exceed .499, so
errors of .00001 per terminal charge frequency and odd rate add at most
(.00001)(6.4+0.6+6.3) for ΔX, three ΔW and ΔB. These are required
precisions including numerical and preparation errors.

**False match.** Mix starts −1 and 0 with probability 1/22 on the latter.
The nominal gap .076800 enters the first band. Mixing 4 and 5 with
17/40 on the latter gives .229946 in the second. These are deliberately
selected after seeing the targets. They supply no clock calibration.
The result bounds a missing term under the tested assignments. Neither
contact work nor the duration sum has been identified as a free rest mass.

Replay from the repository root with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_15.rest_binding`.
