# Must a two-vacancy gap recur?

**Yes, in terminal probabilities.** At every sweep age on either full
nine, a prescribed random stop gives probability **above 1/216854** of
two consecutive vacancies strictly between occupied seats. The two
sides may rearrange or translate. Even nine stocks alternating with
eight single vacancies would fail this test while passing the
[width test](moving_ten.md). The floor is small. It excludes perfect
confinement with no such gap, and permits a bound cluster with tails.

[Weights](fragment_sign.json) · [Integer calculation](fragment_sign.py) ·
[Independent subset and sign checks](test_fragment_sign.py)

## 2a · What to compare

Use the [N and P releases](neutral_window.md) on the Level 202 r7904
[guide](front_gap.json), release `20261203-electric-seams-v1`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
This is a calculated follow-up. Park 1557807087 with U on N or a lower
on P. Keep incoming cut 0 or −3 in thirds respectively, parked faces,
all electric writes and the registered order A…G. Holders 1557807085
through 1557806862 in path order count continuing records including
waits. After any number of complete sweeps pick stop 3…39 independently
with the listed relative weights. Read all occupied seats once, including
neutral uppers U, on a fresh trial. Count every attempt.

A million independent trials miss every gap with probability below .01
for ideal readout. Withhold only C on 445–446 (1557806145–1557806147),
keeping the electric wait. Both original low pairs remain on 446…455
with only one vacancy and give zero indefinitely. No wall is added in
the positive test. A gap can isolate a single U. Neither net charge on
each side, permanent escape, a first-hit time, binding energy nor a
mass ordering follows.

## 1 · A bound allowing arbitrary interference

Allow any input with the same nine stocks, including a spectator
reference. The 113,664 patterns without a gap have eight successive
steps in {1,2}. At each of seven phases start with this list. Across
a matching, group by occupancy counts on active pairs and idle sites.
Every block has invariant probability w. A singly occupied bond has
stay norm at most 5/7 by the [electric bound](moving_ten.md).
In a block whose two remaining lists jointly fix d such orientations,
let a and b denote the mass violating any of these fixed bits on the
two sides. All violations are already excluded. Compression to the fixed
bits at both stops has norm at most (5/7)ᵈ by the disjoint gates with
their own electric writes. The two-projection inequality gives
\(2w-a-b\le [1+(5/7)^d]w\). Thus when d>0 the remaining mass on
the first side is at most

\[
(h-1)a+h b,\qquad h\ge 1/[1-(5/7)^d].
\]

Use h = 7/2, 5/2, 2, 3/2 for d = 1, 2, 3, ≥4. If one list is
empty use h=1 and count all exclusions. Delete both lists in either
case using only earlier rounds. After 22 rounds the post-A list empties.

Start with total mass at count 22, after A. Substitute these inequalities
in reverse round order, keeping actual times one count apart. For each
chosen block and side use its largest pending coefficient on the whole
remaining mass there. Add coefficients on previously excluded patterns.
For unlisted gap patterns, charge the whole block whenever any such
pattern exists. Take the maximum over disjoint blocks separately on
each incident matching. Including the original gap term gives exactly
the certified inequality

\[
128\le\sum_{t=3}^{39} w_t\Pr(\mathrm{gap}_t),\qquad \sum w_t=27757217 .
\]

Shifting by seven repeatedly, the largest sum of weights in one residue
class gives a long-run lower limit on the average over all counts of
64/19835641. No intervening projection is used.

## 2a · Resolving every gap with exchange signs at arbitrary age

The [single-guide sign decoder](neutral_decoder.md) cannot resolve this
event on arbitrary inputs. At launch the [reflected alternative](moving_ten.md)
agrees on all single-guide charge and swap-sign histories preserving that
symmetry, yet puts at least one U outside 446…455 with probability
\(4p(1-p)\), for the positive erasure weight p there. By permutation
symmetry at least 442/446 of that probability has a U at or below 441.
Only one other U at most can bridge five or more links back to the first
charge, forcing the gap. The original has zero. This control changes the
preparation.

One independent reference nine suffices without known empty seats.
Supply coherent terminal comparisons between
copies as in the [two-guide comparison](history_sign.md), here on neutral seats only.
Measure charges on both guides, resolving neither U nor vacancy. Given
each target charge layout, uniformly pair its M=447+m neutral seats
with those of an independent low-line release of the same inventory
(m=1 N, 2 P). Average over all reference layouts. Record the odd signs
on disjoint cross-guide pairs, with calibrated routing outside the free
clock. Let \(r_i\) be the odd rate and \(d_{ij}\) the joint odd rate.
The random reference seat is diagonal with U weight \(a=m/M\), so
the U probability on target i is \(p_i=(2r_i-a)/(1-2a)\).

For P also read the target-only odd rate \(o_{ij}\) on fresh trials.
With \(b=2/[M(M-1)]\) and \(s=p_i+p_j\), the probability of both U is

\[
p_{ij}=\frac{4d_{ij}-b-(a-b)s+2b o_{ij}}{1-4a+2b}.
\]

Indeed the random reference pair has diagonal
\((1-2a+b,a-b,a-b,b)\) in order 00,0U,U0,UU. Its only possible
off-diagonal element up to conjugation, 0U against U0, is real by
random order and equals \((\langle B^*B\rangle-m)/[M(M-1)]=b\)
by the [conserved upper comparison](free_sector.md). This uses
\(\langle B^*B\rangle=4\) on the reference, testable by pair signs.
The product of the two cross swaps has mean equal to the trace of
the product of the two pair densities. Expanding the odd projectors
gives the formula. Sum over candidate U sets giving the gap, then
average over target layouts. No postselection is needed.

For instance, sum the estimates using the actual cross bits. On P
sample one uniform internal pair on a separate trial and add
\(2/(1-4a+2b)\) times its odd bit if that candidate gives the gap.
This works in expectation across layouts since the formula is linear.
At most four cross pairs are odd, so the combined signed score lies in
[−18,32] (at most six odd coincidences and each seat occurs in at most
448 candidate pairs). The million-trial sensitivity above applies only
to the direct bit. Sign calibration and sampling errors must be propagated
separately.

**Control.** Put one target U on i,j with equal amplitudes and relative
sign ±, the other elsewhere. Both have \(p_{ij}=0\). Omitting the internal
sign term creates a false difference 1/49393, larger than the certified
floor. A correlated reference can invalidate the product
calculation. These are additional detector assumptions, with no change
to the two free releases.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.fragment_sign`
from the repository root.
