# Can rearranging the neutral members erase the separation in price?

**The two low lines of either charge remain cheaper than any complete contiguous split, even when the vacancy and neutral uppers are allowed arbitrary amplitudes.** The comparison keeps all nine exchanges on. It covers a coherent combination of placements, neutral orders and cuts. It concerns the conserved mean of the [duration response](band_cost.md), in radians per four matched counts. No external receiver has yet registered this much work.

| Mobile guide | Both tagged lines | Any complete split | Required increase of this mean |
|---|---:|---:|---:|
| N | < 3.069 | > 3.253 | > .184 |
| P | < 3.206 | > 3.267 | > .061 |

[Receipt](slot_floor.json) · [Spectral replay](slot_floor.py) · [Fast checks](test_slot_floor.py) · [Subset with symmetric vacancy order](band_cost.md) · [Three tags and motion](whole_move.md)

## Same test and one less restriction

Use [the two mobile preparations](../row_14/mobile_charge.md) on the ten active holders 1557806147 to 1557806862. The parked left companion is 1557806145. Keep the same exterior, all electric waits and writes, and parked faces. The contacts come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The release and measurements are simulated. As before add the parked link's constant 1/3 to both P entries if it is included.

The upper U and the vacancy have the same electric charge. The holders can tell them apart by occupancy. At a chosen offset a binary detector asks whether the nine occupied members can be divided into two nonempty contiguous colour singlets, [including a lone weak member](singlet_cuts.md#an-extra-question-for-the-holders). Ask the duration question on separate copies. The added trials allow any split input in the full signed inventory. Resolving a position within a split can produce exactly such a preparation outside the old price comparison.

## Why no sector is missing

Suppress which neutral slot is vacant for the moment. On a given charge layout there are two choices on N and three on P. Each visit permutes choices when two neutral members meet. Otherwise it acts on the charge or colour, carrying the same slot order. Every electric square is independent of the choice. Hence the uniform sum over the vacancy and the space perpendicular to that sum are separately preserved by every generator, every visit and the mean over free sweeps F. Even a coincident sweep eigenvalue between the sectors cannot mix their price matrix elements.

The [previous calculations](band_cost.md#a-conserved-comparison) covered the uniform sum. Use one new direction (1,−1) on N and two (1,−1,0), (1,1,−2) on P, each normalized. These add 6,300 and 8,400 directions respectively. Each complete inventory has 12,600 directions, with the same five-dimensional common colour-singlet sector per layout. The new stationary floors concern **all** directions in the complement, without a split condition.


| Complement | Smallest numerical price, rounded down | Lower bound with allowances |
|---|---:|---:|
| N | 3.395472 | 3.395 |
| P | 3.975435 | 3.975 |

The two low lines remain the two cheapest in each complete signed inventory. This removes the symmetry assumption from the comparison. Preparing the two lines is still supplied.

Write Q for their projector transported to the chosen visit and S for the complete split question. On N any direction outside Q costs at least 3.395, using also the earlier symmetric floor of 3.852 outside Q. In a certain split the weight in Q is at most .362 from the measured compression Q S Q. Thus

    F ≥ 3.395 I − .390 Q,
    mean on a split ≥ 3.395 − .390 × .362 = 3.25382.

The stronger 3.545 bound remains restricted to the symmetric subspace. On P the [three-line bound](band_cost.md#a-conserved-comparison) F ≥ 3.370 I − Y L Y† holds unchanged, since even the cheapest new price exceeds 3.370. Here Y contains the three lines at the chosen offset and L = diag(.247,.166,.152). The measured B = Y† S Y already used the physical layouts. Thus the same 3.267 floor applies. Neither proof requires S to preserve the symmetric subspace.

## What does leaving a record change?

At any one stop on the low release let a fresh pointer copy just the binary S answer coherently. Compare against the same release with the pointer blank. Let the guide continue freely. **Keeping every trial and ignoring the pointer, the conserved mean rises by more than .109 on N and .077 on P.** These are lower bounds inferred from the recorded frequencies and calibrated dynamics, for every mixture and superposition of the two lines. They require an ideal projection with no additional operation, and no reset or later erasure. A certain split control gives zero change since it has just one possible answer.

Indeed the mean after copying is the initial expectation of S F S + (I−S) F (I−S). On N the weight lost from Q is the expectation of 2B(I−B), now with B the two-line compression of S. Its eigenvalues before applying this polynomial lie in [.333,.362]. The increase therefore exceeds

    3.005 + .390 × 2 × .333 × .667 − 3.069 > .109.

On P use the three-line B. The price after copying is bounded below on the two low lines by the leading two-by-two block of

    3.370 I − B L B − (I−B) L (I−B).

Subtract the two original prices on the diagonal. For each of the four offsets the [test](test_slot_floor.py) checks by exact integer minors that this difference exceeds .0779 I on the stored rates. The [tomography allowance](band_cost.md#a-conserved-comparison) e = .0002 on B can move the block by at most 2 ‖L‖ e (2+e) since both exact contractions have norm at most one. Allow another .0001 on the original prices. More than .077 remains.

A yes branch alone has the split floor as well. Neither that conditional statement nor the unread comparison identifies the energy supplied by an apparatus. The two questions address changes in the mean duration response, with all nine contacts present. They do not measure how much work a collision must transfer, price other colour sectors or arbitrary interleaving, or identify absolute rest masses.

## Checking the extra lines

Use the [alternating calendar](../transfer/calendar.md) to suggest trial columns and check each one on the native four visits. Follow the [residual argument](steady_floor.md#counting-the-lines-and-numerical-scope) separately in each complement. For each trial use its residual plus 1.1 × 10⁻¹⁰ divided by the nearest chord within that complement. The receipt bounds this ratio r by combining the largest residual and smallest chord within each batch. The chords are measured against **all** other lines in the complement. Since every r < .01, the spectral disks are disjoint and exhaust the dimension. The column error up to phase is at most √2 r/.99. Every cut has magnitude at most six, so ‖D‖ ≤ 4 × 9 × 36/108 + 9π/2 < 27. Subtract 80r + 10⁻⁸ from each price. As in the original comparison the spectral enclosure assumes the numerical assembly and evaluation allowances. It controls the ideal stationary mean, with no short-delay approximation claimed for an arbitrary input.

The quick test checks the split and pointer inequalities, the summary bounds and the invariant spaces on the physical layouts. The final command recomputes the spectral summaries separately, about five minutes and 1.4 GB on the test machine.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_slot_floor"
.venv/bin/python -B -W error -m "$p.slot_floor"
~~~
