# The first two charge gaps and a comparison that removes the flight

**Observers 1951 and 1950 resolve two distinct excitation costs on the
same holding experiment.** The first changes almost ninefold with the
electric preparation. The second tracks the first plus **1/6 radian per
count**. Twelve frequency comparisons of that difference recover the same
electric coefficient. Omitting two alignment operations gives an apparent
scale dependence even with the law unchanged.

[Pass probabilities](threshold_split.json) · [Propagation](threshold_split.py) ·
[Independent checks](test_threshold_split.py) · [Earlier single gap](../row_02/charged_pair/gap.md) ·
[Comparison with two moving charges](bias_response.md)

## 2a · What to prepare and record

Keep the [Level 4 apparatus and all fifteen electric prices](../row_02/charged_pair/formation.md)
of the eight-lower experiment, release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
As in the [gap experiment](../row_02/charged_pair/gap.md), take the packed
fields alternating f and −3−f across the join as well. Retain its strict
source, compensating exterior and booked exchanges with their reciprocal
writes. Use equivalent calculated copies. The selected matching, coherent
sign measurements and aligned counts are supplied. These are follow-ups
to the deposit.

Only 1949,1951,1950,1938 change in these trials. In this order use L
for a lower, · for a vacancy. The other six lowers and six vacancies
stay in place. Make two starts on the same wiring.

* **P** is packed LL··. **D** is ··LL, obtained by whole exchanges
  through the join, on both flanking contacts, then through the join
  again. Compare all electric writes. These bookings precede the clock.
* Measure the [whole-exchange sign](../row_02/charged_pair/single_end.md)
  on 1951–1950. On D only, book a whole exchange on **each** flanking
  contact. This keeps D fixed and maps its one-transfer alternative
  ·L·L to L·L·, the same alternative as on P.
* Hold for n continuing counts on each participant's clock, including
  waits. Each count serves the eight within-cell contacts and retains
  all other prices. No intermediate outcomes are recorded. Undo the
  two flanking exchanges on D.
* Read the join sign again. On separate copies first pulse by −i the
  lower at 1950 for P, or at 1951 for D. Multiply initial and final
  signs. Score zero on equal join labels, using a fair coin to turn
  zero into a binary answer. The two expectations, ordinary plus i
  times pulsed, define Zₚ(n) and Zᴅ(n). All attempts count.

The first sign σ leaves amplitudes (start + σ alternative)/2 before
normalization. Multiplication by σ and summation cancel every diagonal
contribution. Only the return to the one-transfer alternative can
interfere with the unchanged start at the second sign. Writing F(n) for
that return amplitude and E for each start's angular price therefore gives

    Zₚ(n) = exp(i Eₚ n) F(n),       Zᴅ(n) = exp(i Eᴅ n) F(n).

This identity holds for any common evolution in the one-transfer block.
It requires the two reference words to remain sharp. It does not require
a pure stationary line at launch.

## 1 · Why the second threshold is sharp

These are positive differences of **unfolded holding prices** above the
lowest line, restricted to eight lowers and eight vacancies with this
exterior and matching. Degeneracy gives zero differences. No assertion
about the ordering of phases folded modulo 2π is needed.

Use the [single-cell price formula](../row_02/charged_pair/gap.md#1--which-lines-can-lie-below-the-packed-word).
Put g=π/4, d=(2f+3)/72, h(r)=√(g²+(d+r/12)²)−g and δ=2h(0).
One transfer gives a lowest line at −δ relative to P, with the next
line at 2g. Each cell conserves its occupancy throughout the hold.

For two or more transfers, count displaced charges on each arm from
the outside towards the join. When r have already been counted,
the possible costs of the next cell, including half of each intervening
link, are bounded below as follows.

| Added | Least cell cost |
|---:|---:|
| 0 | r(r−1)/6 |
| 1 | r²/6−h(r) |
| 2 | r(r+1)/6+1/12 |

The first nonempty cell either adds two at cost 1/12 or adds one at
cost at least −h(0). In the latter case reaching two costs at least
1/6−h(1)−h(0) in total, above .15 since h(1)<.010 and h(0)<.0012.
After two, every further cell costs strictly positively, using
h(r)≤h(0)+r/12. Thus only a double change in the innermost cell on
**each** arm attains 1/6. This is D. The check computes the minima in
all 1,107 occupancy blocks covering 12,870 words. The two first distinct
gaps above the ground are δ and δ+1/6.

Independently, the electric writes from P to D on the central three
links are +3,+6,+3. The squared-price increment on f,−3−f,f sums to
18 for all four f. Exchange costs vanish on these two sharp starts.
Consequently the model predicts Eᴅ−Eₚ=18χ with χ=1/108. The
[independent contact calibration](turn_scale.md) bounds χ between
.009259239 and .009259280. Together with the [previously measured
δ](../row_02/charged_pair/gap.json) this predicts the second gap within
3.7×10⁻⁷ per held count. The comparison transfers the angular price
convention across guides.

**Probe control.** A field or charge question diagonal in the words
preserves every cell occupancy. From a lowest one-transfer line it
cannot excite either P or D. Occupation of 1938 on the nearest-cell
ground ray has its first positive transition at 2g+δ, with matrix
element norm above .49. A whole exchange across the join changes the
cell counts and reaches the lower transitions. The gap of a measured
response therefore depends on the allowed probe.

## 2a · Two finite checks

**Thresholds.** Draw n as the sum of fourteen independent uniform delays
from 0 to 3. Compare the averages of Z at n and at n+1. Take the argument
of the second divided by the first on the short positive branch. The
wanted line has positive phase because the one-transfer price lies
below the sharp reference. The other relative phase rates are
−2g and −4g−δ on P and the same plus 1/6 on D. Their single-delay
attenuation |cos(ω/2)cos ω| is below .13, so residual leakage is below
.13¹⁴. The measured magnitudes exceed .17. Both gaps follow from at
most 43 counts, without a spectral filter fitted to the second result.

| f | P gap | D gap | Probe bins |
|---|---:|---:|---|
| −1, −2 | .00024559028 | .16691225694 | 871,872,873 |
| 0, −3 | .00220893216 | .16887559883 | 891,892,893 |

**Scale test.** For N=32768 choose the central bin by rounding
N(2δ+18χ)/(2π) from the two earlier calibrations. Their entire intervals
give the same bin. Also test its two neighbours. At ω=2πk/N form
the Fourier means with weight exp(−iωn)/N of

    A(n) = Zᴅ(n+1) Zₚ(n),     B(n) = Zᴅ(n) Zₚ(n+1),    0 ≤ n < N.

Pair independent copies conditional on a common n. For the real part
choose equally between the two ordinary signs' product and minus the
pulsed product. For the imaginary part choose equally between the two
cross products. These use the signed scores above. A plus probability p
returns the corresponding component as 4p−2. Use four delay schedules
(1±cos ωn)/N and (1±sin ωn)/N as in the [bias comparison](bias_response.md).
Half the first difference minus i times half the second gives the
Fourier mean. No coherent delay register is required.

Where B̂ is resolved, read arg(Â/B̂)/18 on the calibrated branch.
For matched motion A(n)=exp(i18χ) B(n) **at every n**, even at zeros
of the common flight. Hence no change can survive this comparison at
any resolved bin in this preparation. This excludes a frequency-dependent
relative price with this detector. An effect common to both arms cancels.

* On all twelve comparisons the inferred coefficient differs from
  1/108 by less than 1.2×10⁻¹¹ on the rounded data.
* Omit the two flanking alignments on D and their inverses. The spread
  across the three bins exceeds 3×10⁻⁶ at every bias under the unchanged
  law. The two flights now start at different positions.
* As a changed-interaction control add a price ±2π/N per count on
  D, chosen with equal probabilities once per trial. This replaces
  Zᴅ(n) by Zᴅ(n)cos(2πn/N), leaving both endpoint readings at 0,N
  unchanged. The spread exceeds 3.8×10⁻⁵ at every bias. A matching
  hidden detector phase would mimic this effect.

Allow error ε≤10⁻¹⁰ per final binary probability including timing,
preparation, phase control and rounding. Each threshold has error at
most 2 asin((2√2 ε+.13¹⁴)/.17) on the stated line windows. Each
Fourier mean costs at most 8√2 ε. Both magnitudes exceed .00250 in
every test. The coefficient then costs at most
2 asin(8√2 ε/.00250)/18, below 5.1×10⁻⁸. These are precision requirements
on the comparison, with no sampling claim.

**Scope.** The thresholds concern a lower and its deficit in a selected
matching. Neither is established as the rest energy of the lightest
free charged excitation. The measured split is an electric price in
a fixed sector. A coupling that changes with scale after correcting
for motion, and its physical onset, remain open.

[Receipt](threshold_split.json) in trillionths. The two line entries
are P,D, each indexed by stop and real or imaginary component. Each
frequency panel indexes bin, schedule (+cos,−cos,+sin,−sin), product
(A,B) and real or imaginary component.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$p.threshold_split"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$p.test_threshold_split"
```
