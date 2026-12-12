# Does the free clock select the change in price?

**No timing onset appears in this released bridge test.** A second
visitor reads a beat of 1/36 radian per local record on an unprobed
charged pair. The same reader can tell one visit from two. Yet moving
one visit through any of 256 slots gives the same terminal prices. In
contrast, moving two booked exchanges shifts a half-response rate by
a factor of five while leaving the whole unprobed return unchanged.
The half point belongs to the timing of those exchanges.

[Design](DESIGN.md) · [Acquisition](acquire.py) · [Records](records.json) ·
[Independent reader](read.py) · [Comparison](comparison.json) ·
[Finite proof](Free.lean) · [Tests](test_free.py)

## Which observations are compared?

This is a **simulated follow-up** on the complete Level 4 sphere of
release `20261203-electric-seams-v1`, seed 2026120113. The mounted
manifest SHA-256 is
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [two-cut loader](../two_cut/acquire.py) checks the sharp 403–400
rank-23 appointment and the enrolled routes. Use the full strict
column on fresh copies, keeping both private coins. As in the
[two-cut study](../two_cut/README.md), a commissioned balanced
preparation moves the alternatives to 483–482. Transposing 482 and
481 through 483 places the charged lower and neutral upper on
481–483 with a neutral upper at 482. No archive outcome selects a
location. The charged alternatives have opposite amplitudes of
equal magnitude.

* **Writer.** At 480 move colour 1 to seat 290 through 483 and 481,
  restoring the two intermediates before the field appointment.
  Dwell for one record, then reverse. The signed bridge 481→483
  gains one charge third. The other affected seams have the same
  shifts on both alternatives. All writer links are graph bridges.
* **Reader.** On a separate appointment exchange colour 2 at 291
  with the writer at 480. Record the work of the second colour
  crossing that bridge after staging. Compare three settings on
  separate copies. One reads directly. The other two book the
  terminal c1 return, with either no phase or a quarter turn on
  the left lower just before that return. Access, reset and echo
  costs are outside the crossing price. All outputs count.
* **Address control.** Measure the initial location on separate
  copies and ask again at a chosen dwell. Keep both initial outcomes
  and the resulting two conditional probabilities. Their difference
  is σ, the sign of the address comparison. The one-time probabilities
  stay ½, ½ in every arm. The two-time comparisons can differ.
  A retained initial location mark removes the terminal contrast.

The clock counts 260 continuing records of each participating reader,
matched under [c3 and c6](../../../SPEC.md#declared-construction).
Visits may occupy records indexed 2 through 257. Age k counts back
from 257. The release arm books no target exchange and no intermediate
c1. The pulse is the only intervention during the probed wait. The
control arms exchange 481 and 483 before records 130−r and 258−r.
This leaves r candidate visit slots after the second exchange.
Staging occurs between field appointments. The balanced stocks,
programs, clock, quantization c4 and terminal analyzer are supplied.

## What the charge records predict

Let n indicate the lower at 481. The two signed bridge readings in
thirds are E = 1−3n and −1. The second visitor pays
((E+1)²−E²)/18 = (1−2n)/6 on the first cut. The direct mean is
zero. On the two loaded arms the bare sums of squares are 5 and 2.
With the visitor held they are 2 and 5. The registered face step
continues, but a bridge has zero coefficient in every face boundary.
Away from the cut the two alternatives have identical fields. Quiet
service of these singles leaves them in place. Thus the relative
angle per dwell follows from the local electric factor with divisor
108, even when the common exterior is omitted.

For visit bits a and record signs σ, the signed contrast is

~~~text
Z = exp[−i ω Σ σ(t) (1−2a(t))],       ω = 3/108.
~~~

The terminal echo exchanges the signed column with the central
double blank. Projection onto the orthogonal single direction leaves
a left-lower probability (1−Re(qZ))/4 for q = 1 or i. This gives
W(q) = (1+Re(qZ))/12. The reader therefore recovers
Z = (12W(1)−1) + i(1−12W(i)). Direct, echoed and quarter-turned
prices are means on separate copies.

Only the empty comparisons at waits 0 and 1 calibrate ω, from the
principal relative angle. Waits 13, 31, 61 and 127 test it. The
price records give 0.0277777778 radian per record. Frequencies
differing by whole turns per record alias on this clock. For a single
visit define H(k) = Im(Z(k) conjugate(Z(empty))) / sin(2ω).
The sharp address comparisons alone predict H(k) = σ(257−k).
No pulse price sets the frequency or the address signs.

### Why an arbitrary terminal reader has the same limitation

[Free.lean](Free.lean) multiplies the individual registered factors
for an arbitrary finite list. In the frame undoing the final swap,
let K count records on which the visitor bit and the swap parity
differ. At length N the two accumulated costs are exactly 5N−3K and
2N+3K. The result fixes every joint amplitude on the loaded pair
and any untouched reference up to common exterior factors. Thus any
fixed measurement of that output gives identical records in
distribution at equal N and K. On release K is simply total visit
duration. This applies even to other superpositions on those two
arms. It excludes using the writer's history, an intermediate tapping
device or a separately interfering path around the whole protocol.
The proof assumes the calibrated two-arm reduction. Acquisition
checks the chart, Gauss moves, quiet service and factors separately.

## Matched clock and duration

Draw a single age with probability proportional to exp(−sk),
k = 0,…,255. The same finite normalized weights apply to every
protocol. In the control arms σ is negative exactly for
r ≤ k < r+128. Summing this interval in the geometric series predicts

~~~text
H_idle(s) = 1
H_r(s)    = 1 − 2 exp(−rs) / (1 + exp(−128s)).
~~~

| Slots r | H(1/64) | H(1/36) | Half rate per record |
|---|---:|---:|---:|
| Free wait | 1 | 1 | none |
| 0 | −0.761594 | −0.944456 | 0.00858291 |
| 32 | −0.068461 | +0.200610 | 0.04319792 |
| 64 | +0.351946 | +0.671361 | 0.02057747 |
| 128 | +0.761594 | +0.944456 | 0.00858291 |

The half rate is the crossing halfway from H(0) to its limiting
signed value, computed from the 256 price comparisons. For r = 32
the initial change has the opposite sign. The subtracted term has
logarithmic slope 128/(1+exp(128s))−r, so each control has just one
such crossing. The two endpoint rates are log(3)/128 and the middle
rate is acosh(2)/64. All four controls have the same unprobed
channel, since N = 260 and K = 128. Their two empty echo prices
are 0.166152792378 and 0.092573552376. The free arm has the same
one-time charge profiles and a different empty phase.

As a second check, two visits 128 records apart cancel in every
controlled arm. Two adjacent visits at ages 0 and 1 shift the angle
by ±1/9 radian. In the free arm **both** choices give +1/9.
Marking the first location gives zero contrast in every experiment.
There are no missing outcomes.

These are deterministic expectations on a price grid of 10⁻¹².
Half a division per quadrature contributes under 9 × 10⁻¹² to one
complex contrast. The two clock records give under 2 × 10⁻¹¹
radian uncertainty in the step, hence under 5.3 × 10⁻⁹ over 260
records. The largest observed normalized discrepancy is
4.06 × 10⁻¹⁰. No finite sampling precision is claimed.

## Consequence for the scale test

The [published criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
asks for a scale-dependent coupling and its predicted onset.
This terminal phase comparison is sensitive to total exposure.
The direct electric price is unchanged. The controlled half point
can be placed on either side of an independently measured free beat
by moving the swaps. Neither the beat nor the static profile alone
predicts this onset. A source-selected onset, a lightest charged
excitation and an intrinsic coupling change remain unestablished.
This obstruction concerns the bridge code with commuting idle
phases. A freely mixing charge or another receiver with access to
propagating records would need its own test.

## Reproduce

From the research repository, with NumPy, NetworkX and Lean.
The decoder alone uses the Python standard library. Acquisition
checks the mounted manifest by default. Add `--local` for only
the pinned local sphere checks.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.free_scale
d=model/candidate_laws/reciprocal_seam/openwave/row_23/free_scale
python3 -B -m "$m.acquire" | diff -q - "$d/records.json"
python3 -B -m "$m.read" | diff -q - "$d/comparison.json"
python3 -B -m unittest "$m.test_free"
(cd Lean && lake env lean "../$d/Free.lean")
~~~
