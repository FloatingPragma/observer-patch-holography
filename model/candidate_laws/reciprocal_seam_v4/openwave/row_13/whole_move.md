# Do three ordered tags move together without a singlet cut?

**The fifth occupied seat moves one link while all three ordered answers repeat and every contiguous singlet division is rejected at both readings.** For either direction this joint record occurs on more than 1.04% of all N launches and .63% of all P launches. The same moving tags can also accompany a split at both readings. An extra check at the ends singles out a smaller set of moves on which the contact generator preserves all three tags and excludes every such division.

[Receipt](whole_move.json) · [Calculation](whole_move.py) · [Checks](test_whole_move.py) · [N preparation](mobile_nine.md) · [P preparation](../row_14/mobile_charge.md) · [Which cuts count](singlet_cuts.md)

## Two actual records

Use the ten holders from 1557806147 to 1557806862 and companion 1557806145 parked to the left. The Level 202 radius 7,904 contacts come from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Keep the same exterior, parked faces, electric writes, common colour chart, matched continuing records including waits and two supplied low lines per preparation. N and P describe nine occupied seats with total mobile charge zero and +1 e respectively. Exclude the parked companion from both the grouping and the split test.

At any chosen sweep take a fresh copy. On that same trial read immediately before and after visit C, which exchanges on links 4, 8 and 0. Seats are numbered 0 to 9. Record the fifth occupied seat (4 or 5) and require three consecutive occupied triples, each with two positives in an even exchange sign. Retain the order of the three triple charges. Call success with a specified order Tα. The minority charge +2/3 on N or −1/3 on P can occupy any of the three places. Require the same Tα at the second record, and a change of centre. Also ask at both records whether any cut along the guide can divide the nine into two nonempty colour singlets. Preserve coherence within an answer. A second version restricts the cut to the vacancy.

At fixed layout Tα acts as zero or the three-even projector

    E = (I+S₁₂)(I+S₃₄)(I+S₅₆)/8

on positive ranks. Each [split projector](singlet_cuts.md) acts as zero, identity, or D, the two alternating triples on ranks 123 and 456. Since S₁₂D = −D, ED = DE = 0. The yes/no Tα and split questions commute. Recording every individual sign on failures could conflict with D because S₃₄ does not commute with D.

**The cut across the vacancy is always rejected in a tagged crossing.** The vacancy must change places with the centre at link 4. Both before and after, there is a complete tagged triple on either side of the vacancy, so the left positive count lies between two and four. Only a count of three admits a singlet division there, and it requires D. Thus including both no-gap records leaves the [original](mobile_nine.json) [rates](../row_14/mobile_charge.json) unchanged. On the first reading a different vacancy location cannot contribute to a crossing even without this additional record.

**Allowing every cut is more demanding.** On Tα it suffices to ask whether both end ranks are positive. Otherwise a weak end member is itself a colour singlet. For example, with C denoting a positive, U an upper, L a lower and 0 the vacancy, UCCCL0CLCC on N admits Tα with the three-even colour ray. The central L can move and the end U can stay, so this word can pass the moving tag test while it gives a split at both readings.

| Joint probability per attempt, each direction | N | P |
|---|---:|---:|
| Same ordered tags and crossing, reject vacancy split twice | > .0256 | > .0157 |
| Also reject every cut twice | > .0104 | > .0063 |
| Instead report some split twice | > .0046 | > .0026 |
| Both ends fixed as below, all cuts rejected | > .0058 | > .0035 |

All three charge orders contribute separately to the second row. Among the moving tags, rejection of every cut at both stops accounts for over 39% on N and 36% on P. These percentages use the same two-record experiment for numerator and denominator.

## An invariant part of this move

At the first reading one may also require the vacancy at the destination and positive pairs occupying seats (0,1) and (8,9). This is the fourth row. There are 18 allowed layouts per inventory, three charge orders times three weak positions in the middle triple times two vacancy positions. Allow both centre directions in their span. The outer exchanges act as +1 on their even pairs. Link 4 only interchanges the vacancy and the centre, leaving occupied ranks in order. All electric factors preserve these conditions. Thus each ordered subspace is invariant under the **full generator of C**. Every split projector gives zero there. At any point in this evolution a binary check for the same ordered tag, positive outer pairs and a vacancy somewhere in {4,5} would pass. The check leaves the two centre directions coherent. Resolving the exact vacancy during the visit can change the crossing probability. At D a vacancy at 4 can exchange with seat 3, outside the protected pair. No intermediate clock reading is assumed. This argument covers one visit, with no such protection claimed on the next matching.

For the moving branch the two outer pair populations are conserved by C. Checking both pairs at the end is equivalent to requiring them also at the beginning. The receipt counts this subset at the end, with all other trials scored zero. Its share of the moving tags exceeds 22% on N and 18% on P. The event concerns one member's move. It gives no persistent names to the other members, no rigid translation and no threshold for arbitrary fragmentation.

## Cross-checks

The [calculation](whole_move.py) propagates every first answer on all 12,600 coordinates. Withhold only exchange 4 and retain its electric wait. No centre change occurs. Independently, on each incident layout, for unlike labels write the transfer probability on link k as

    hₖ = (g sin ω / ω)²,   g = π/4,
    ω² = g² + [(Fₖ² − Fₖ′²)/216]².

The probability of crossing is the incident weight times h₄. Summing over the two first split answers leaves that total intact because the crossing effect on Tα is diagonal in layouts. When both ends were positive, retaining them contributes an additional factor 1−hₖ per outer pair with a weak inner seat and 1 per all-positive outer pair. Each retained output then has one possible incident layout. The two factors multiply to at least 1/4 since hₖ ≤ 1/2. Indeed g ≤ ω < π here and sin(ω)/ω decreases on that interval. This predicts the disturbed two-record rate without summing amplitudes over unrecorded paths.

In `histories` the first index is the earlier reading and the second the later one. Index 1 rejects all cuts and 0 reports a split. The four entries per reading in billionths are the two lines and their normalized sums with phases 1 and i. The [integer checks](test_whole_move.py) use the [two-column reconstruction](mobile_nine.md#precision-and-scope) on each effect, allowing .00002 operator error including calibration and rounding, summed for linear combinations. The vacancy-only row uses the original crossing comparisons and their tolerances. All bounds hold for coherent superpositions and mixtures on the stated lines since a whole free sweep only changes their phases. Use fresh copies at each sweep. The preparation evolves freely up to the first reading. No reset occurs between the records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_whole_move"
~~~
