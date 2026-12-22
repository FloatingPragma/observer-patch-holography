# Can Thread's two blocks transport a common bearing?

**No, if a bearing uses the calibrated triplet itself as a real
spatial vector up to phase.** Already the first opening around
corner 0 contradicts that identification on both L3 spheres.
There is also a separate check on actual hand readings. Replacing
the triplet at crossings by the rotation of the doublet in one
fixed frame makes the recorded pattern much less likely.

[Retrospective plan](PLAN.md) · [Reader](read.py) ·
[Results](results.json) · [Checks](test_bearings.py)

## Which records?

Use the [complete settlements](../REPLAY.md) for 1503001 and
1513001. Home 0 has both local and received records at seal.
Use [its verified copy](../phase/manifest.json) for the first
and [its exported delivery](../confirm_view/hashes.json) for
the second. Keep active labels 1–22, each counting π/(6 log 3)
on its origin's reference clock. Labels impose no measured
synchronization. The two openings remain separate.

The forecasts use the delivered opening pairs, appointments
and comparison words, with the stipulated instrument, OPH axes
and [link recurrence](../../unison_loom/connection.py).
The initial link on a seam is the port pulse fixed by the first
opening difference. Subsequent updates use the recorded gains
and the calibrated circuit force. Neither circuit meter values
nor steering meters, private errors, seeds or hand outcomes
enter these calculations. These are conditional comparisons
given the settings through a read. An observer can check them
after receiving the reports. All outcomes existed before this
test was proposed.

## 2b · A finite obstruction independent of home bases

Take the product around one corner of the calibrated links used
for a given active label, using the inverse on a reversed edge.
This tests a **hypothesized common spatial connection** with one
frame per home at that label. It uses no trip time. No hand
needs to have travelled the circuit. Denote the triplet and
doublet products by $T,D$. Put

$$
 A=\frac{(\mathrm{tr}\,T)^3}{\det T},\qquad
 B=\frac{(\mathrm{tr}\,D)^2}{\det D}-1 .
$$

Independent home bases cancel along each block up to conjugation
at the start. Scalar phases cancel in both expressions. A real
orthogonal triplet up to phase requires $A$ real. For a common
proper rotation of angle $\alpha$ the vector eigenvalues are
$1,e^{\pm i\alpha}$ and the spinor eigenvalues are
$e^{\pm i\alpha/2}$, up to phases. Hence
$B=4\cos^2(\alpha/2)-1=1+2\cos\alpha$ and **$A=B^3$**.
Reversing a circuit merely conjugates both quantities. Curvature
can change the rotation without breaking this identity.

At the first opening the triplet pulse is
$I+(\exp(i\theta)-1)P$ for the [rank-one port projector](../../chime/ports.py),
with $\theta=(lo-hi)/(2\sqrt3)$ and reversed sign for an
inverse. Its determinant is $\exp(i\theta)$. For corner 0 take
edge indices 1, 0, 2, 3, 4 in order, reversing the last.
The reader takes the exact binary ratios of the opening numbers
and uses 45-decimal interval arithmetic for the ideal pulse
formula including the golden-ratio axes. It checks the strict
bounds below separately from the 22-label floating-point replay.

| L3 opening | Interval for Im A at corner 0 | Smallest \|Im A\| | Smallest \|A−B³\| |
|---|---|---:|---:|
| 1503001 | (0.2686674825, 0.2686674827) | 0.000003675 | 0.02343 |
| 1513001 | (0.2741383609, 0.2741383611) | 0.000032232 | 0.03479 |

The minima are numerical over all 642 corners and 22 labels.
All 14,124 comparisons on each opening miss both identities by
more than $10^{-7}$. These are overlapping settings. One
certified circuit suffices for the finite contradiction.
This tests the calibrated product. Independent determination
of each matrix entry from the detector remains open.

## 2a · A separate prediction at the hand detector

What if the triplet really rotates as the doublet's spin
direction when a hand crosses? Consider a specified replacement.
At each crossing let $T_e,D_e$ be the forward link blocks.
With the standard Pauli matrices in the given Cartesian basis use

$$
 (R_e)_{ij}=\tfrac12\mathrm{tr}(\sigma_i D_e\sigma_j D_e^\dagger),
 \qquad T'_e=\exp(i\arg(\det T_e)/3) R_e .
$$

Use the principal argument in the lower-to-higher direction,
the adjoint backwards. Keep the actual comparison words, crossing
schedule, free turns, local pulses, resets, electric update,
doublet and detector calibrated identically. Only the transport
of a hand changes in this comparison. Follow both columns from
PLUS or the last read through **all** slots, including neutral
moves after cancellation. Use every active changed-single sign,
with the stipulated parity of the final home. Match all 314
earlier release forecasts and signs on each opening. The rest
include neutral hands. Duplicate readers agree within
$4\times10^{-13}$ on forecasts and $3\times10^{-11}$ on
characters using spectral and Taylor link updates.

Allow a larger alternative too. If the changed model's projected
triplet and doublet amplitudes have magnitudes $a,b$, arbitrary
relative phase on that path gives a probability in
$[(a-b)^2,(a+b)^2]$. Every subsequent gate preserves the block
split. This covers changing the central phases independently at
crossings, including different cube roots. Magnitudes and the
Cartesian identification remain supplied. A hand with no crossing
since its preparation has identical predictions.

For nominal positive probability $p$, clamp it to this interval
to get $q_*$ before reading the sign. At any allowed positive
probability $q$, the expected nominal-to-clamped probability ratio is

$$
 q\frac{p}{q_*}+(1-q)\frac{1-p}{1-q_*}
 =1+\frac{(q-q_*)(p-q_*)}{q_*(1-q_*)}\le 1.
$$

A shared probability scores one. The product of the factors
therefore has expectation at most one under alternatives obeying
these conditional bounds given the settings and earlier answers.
It is a test of the interval family. It need not be the likelihood
ratio against every member. For the fixed model use its actual
forecast in the denominator. Both calculations use the observed
sign's probability, subtracting $10^{-7}$ upstairs and adding
$10^{-7}$ downstairs on differing forecasts for a conservative
numerical comparison. This allowance is a sensitivity check.

| L3 | Positive / read | Uncrossed controls | Fixed lower log ratio | Free phase lower log score | Informative with free phase |
|---|---:|---:|---:|---:|---:|
| 1503001 | 819 / 3,593 | 58 | 359.82 | 51.19 | 987 |
| 1513001 | 841 / 3,592 | 80 | 400.80 | 44.32 | 1,028 |

The nominal predictions beat both alternatives by more than
the descriptive $\log 400=5.9915$ reference on each sphere.
No claim of a prospective error rate follows from reused histories.

The **locations** matter. The nominal and fixed models expect
830.92 and 816.44 positive signs on the first opening, 839.01 and
807.08 on the second. Under conditionally independent signs the
doubled smaller inclusive count tails are 0.609 and 0.924,
then 0.945 and 0.136. These all-read counts leave the
[earlier calibration warning](../RESULTS.md) on the selected
moving releases intact.

This comparison leaves other detector gains, basis calibrations,
spacetime interpretations, and effective bearings inferred from
other observables open. It establishes no independent depth,
distance, physical spin assignment or gravitational response.

## Repeat from the repository root

~~~sh
python -B -m model.candidate_laws.unison_thread.bearings.read
python -B -m pytest -q model/candidate_laws/unison_thread/bearings
~~~
