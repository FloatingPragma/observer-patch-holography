# Three field writes on the eleven-home guide

**2a · A shared instrument check.** The [face survey](eleven_faces.json)
predicts all 20 first reverse pilots and all 22 first forward readings
at P and Q. Tracing one extra face and its neighbours per receiver
extends the prediction through write three. All 126 signed entries
agree after rounding once to millionths. These are deterministic follow-up calculations in two
representations of the same field rule. They supply a check on
orientations, normalization and local write order.

Use Level 202 r3000, release `20261203-electric-seams-v1`, manifest
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [compact rail extract](rail_match.json) pins the signal and chart
files by SHA-256. Take homes GABCDEHJKLF in the survey by ID, with
contacts GA AB BC CD DE EH AJ BK DL EF. The disjoint receiving seams are
P = 1597177765 → 1597177786 and Q = 1597177412 → 1597177456.

* **Reverse.** At a fresh launch set the electric difference to zero and
  the magnetic pilot to minus the oriented tap incidence divided by 3.
  Read each oriented guide contact after one, two or three field writes.
* **Forward.** Start from the one-positive guide with exterior +1 third
  at G. Hold the colour at home j. The electric difference from G is
  −1 along the path G→j in contact units, zero elsewhere. Start with
  zero magnetic difference. Read the signed tap after the same number
  of field writes on independent copies. Neither test uses intermediate
  monitoring or a material transit time.

## Prediction and missing-face control

Let C be the seam by face incidence (forward dart minus reverse), A the
diagonal face area, B = C A⁻¹ᐟ². The field writes subtract CᵀE/3 from
the magnetic record and add C A⁻¹ times the updated record divided by
3 to E. The normalized face primitives are U₀ = I, U₁ = 2I − BᵀB/9
and U₂ = U₁² − I. Thus reverse contact e at write n = 1,2,3 reads

    pₙ(e) = −Bₑ Uₙ₋₁ Bₜₐₚᵀ/9.

By linearity and symmetry, a forward held reading is the negative path
sum of all pilot increments through that write. For example at K
the three P bins are −333333, −709877 and −799726.

All guide contacts have both incident faces surveyed. The taps have
only their positive face, index 3 for P and 6 for Q, counting from zero.
The missing negative face o cannot contribute through U₀. For U₁,
following its six boundary darts in the chart gives area one. If k_f
counts its sides shared with surveyed face f, the omitted contribution
is ∑_f Cₑf k_f/(81 A_f). Among faces carrying guide contrast only the
positive tap face contributes, once for P and twice for Q. The correction
is −p₁/9 or −2p₁/9 respectively. Omitting it changes three P and six Q
second pilots by 1/81 in magnitude. Using only the second increment for
the held reading misses by over .27 on each panel.

Even fitting one gain per panel at write two fails. In units of 1/162,
the truncated pair (a,b) and full pair (x,y) on BK,DL at P are
(22,2) and (20,2). On CD,DL at Q they are (−11,1) and (−9,1).
For any gain the larger absolute error is at least
|ay−bx|/[162(|a|+|b|)] = 1/972 before rounding.

At write three use the **measured block of U₂** for the positive tap.
For its opposite o let H be the surveyed block of U₁ and
h_f = k_f/(9√A_f). Since o has six sides, U₁(o,o) = 4/3. The missing
U₂ column, tested against each Bₑ, is Hh + 4h/3. The possible extra
intermediate faces trace to one of area 3 at P and two of areas 1,5
at Q. They meet surveyed faces only in {4,12} or {10,11} respectively,
all with zero guide incidence. This proves the truncation **after**
contraction. Omitting the entire negative side instead spoils 19 of
20 third pilots. At write four another transition can connect these
neighbours back to an active face, so the same projection argument
does not suffice. One must check the extra paths or measure the column.

## A stopped-trial control

The two integer displays X = 162 E₂ and Y = 1458 E₃ are readings on
the **same stopped trial**. The calculated support of eleven pairs
satisfies ΔX ΔY ≥ 7(ΔX)² between every two placements. Averaging over
all pairs of attempts proves Cov(X,Y) ≥ 7 Var(X) for every empirical
mixture, including shot fluctuations. At material stop four (20 material
writes), the five stored totals N, ΣX, ΣY, ΣX², ΣXY give ratios
Cov/Var **10.66890565 at P and 9.40309273 at Q**. These use the independent
per-panel sums in `rail_products.json`, 2²⁶ simulated attempts each.
They differ from the paired-panel sample and the 2²⁷ single-bin trials
in `rail_signals.json`.

Uniformly permuting Y across trials keeps both marginal records. The
conditional mean covariance becomes zero. After rescaling each display
to [0,1] on its calculated support, the observed covariances both exceed
.06. Sampling without replacement gives permutation variance
Var(X) Var(Y)/(N−1) ≤ 1/[16(N−1)] on that scale. Chebyshev bounds the
chance of reaching .06 under such re-pairing by 2.6 × 10⁻⁷ per panel.

**2b · Scope.** A common field write counts from the local pilot or
held-field start, separate from the five-write material cycle. The
shared acquisition across archive cuts does not transport this r3000
source to a different release, identify a proper delay or calibrate a
bent bearing. The finite gains label electric bins. A continuum square
and its normal derivative still need an [independent gain test](rail_gain.md).

Run `python rail_match.py` here with the two compact files. Optionally
pass the directory with `rail_signals.json`, `rail_products.json` and `strand_chart.json`
to check their digests and reproduce the extract.
