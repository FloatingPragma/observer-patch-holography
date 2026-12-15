# A mutual response with no simultaneous electric price

**Two charges that move at separate times leave a joint phase signal.**
Changing the electric preparation exchanges the stronger of two frequency
bins. The two individual transition probabilities and a charge clock from
another guide predict the strength in all six bins. Sampling every fourth
count would place the line exactly at the low charge gap. The result with a single
waiting count rejects that identification.

[Observer reports](delayed_price.json) · [Replay](delayed_price.py) ·
[Forecast and controls](test_delayed_price.py) · [Simultaneous moves](mutual_price.md)

## 2a · Two separated moves

Use the Level 1 guide 14–32–35–34–73–53–55–54–57–77 numbered 0…9.
Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
These are calculated follow-ups with the [same placements](mutual_price.md).
Colour A moves 0→9 and B moves 3→7, 3→8 or 1→8. Their routes have 4, 5
or 7 common cuts. Hold the third colour at 2 or 6 for initial field f=0
or −1. Only 73 and 53 exchange a lower and vacancy at each visit. All
electric prices remain active. The exterior is zero.

Prepare the lower on its low home line. Book A's move by whole exchanges,
hold one count and undo the routing. Wait n ordinary counts at home.
Do the same for B. Count n+2 continuing records per participant including
waits. At n=0 the two exposures are adjacent and still separate. The supplied
bookings and analysis lie outside this count. They must restore the writes
and preserve phase. A delay-dependent controller phase could imitate the
effect.

* On fresh launches use just one move. Measure the chance p of occupying
  the high home line on return. On separate copies compare the moved path
  with staying home for the same time. Use a balanced interferometer with
  phases 1 and −i on the test arm, keeping both final locations of the lower.
  Twice the two bright probabilities minus one give the real and imaginary
  parts of Z. This yields p_A,p_B and Z_A,Z_B.
* With both moves use the same interferometer to obtain Z_AB(n), retaining
  every trial. Form C(n)=Z_AB(n)/(Z_A Z_B)−1. Independent single-path
  phases cancel. Also measure the high probability without a reference path.
* Supply the time scale by choosing n from 0…32767 with probabilities
  (1±cos ωn)/N or (1±sin ωn)/N, N=32768 and ω=2πk/N. The detector stays
  fixed. Take half the difference of the cosine Z_AB means plus i times
  half the difference of the sine means, divided by Z_A Z_B. At these
  nonzero bins this is the mean of C(n) exp(iωn), denoted Ĉ(k).

## 1 · What remains after correcting for single moves?

Let 0,1 denote the low and high home lines with angular energies E₀,E₁.
Use U_A and U_B for one moved visit including the return bookings. There is
no instant when both displacements contribute to a cut. Inserting the two
possible intermediate lines gives the entire connected response

    C(n) = C(0) exp(−inΩ),       Ω = E₁−E₀,
    C(0) = (U_B)₀₁ (U_A)₁₀ / [(U_B)₀₀ (U_A)₀₀].

The intermediate low line gives exactly the disconnected product. For
two-dimensional unitaries the two transition probabilities coincide in
opposite directions. Thus, without fitting any joint response,

    |C(0)|² = p_A p_B / [(1−p_A)(1−p_B)],
    |Ĉ(k)|  = |C(0)| |sin[N(ω−Ω)/2] / (N sin[(ω−Ω)/2])|.

The first right-hand side also bounds the squared magnitude of a coherent return through
arbitrarily many excited lines by Cauchy–Schwarz, with equality for the one
line here. This statement requires the same two independent moves and
unitary waiting that preserves the home line. It can fail for joint prices.

Use the [independent Level 4 gap Δ](../row_02/charged_pair/gap.md) at the
same field. On the [common holding convention](bias_response.md) the
active two-position Hamiltonian has half splitting
w=√(g²+[(6f+9)/216]²). The packed-to-transfer gap is Δ=2(w−g).
Therefore Ω=2g+Δ. Transfer of the neutral turn and the count unit is
assumed. There is no clock calibration in seconds.

| f | Δ radians per count | Predicted amplitude from single moves | abs Ĉ(8193) | abs Ĉ(8204) |
|---|---:|---:|---:|---:|
| 0 | .00220893 | .0006240314 | .0000188444 | .0004130064 |
| −1 | .00024559 | .0006255930 | .0005475525 | .0000143437 |

At nominal g=π/4, all strengths agree within 3×10⁻¹¹ on the rounded
reports, including the three route lengths. Bins 12 and 1 nearest the
two low gaps each give less than 2.7×10⁻⁸. The variation here is the
charged intermediate line seen through a finite delay window. Dividing
out the window where resolved leaves the single-move prediction.

## 2a · Held comparisons and a timing ambiguity

* Use only the phase at n=0 and forecast the complex response at seven
  later stops. At nominal g the gap alone would give the same result at
  n=4 and 512 because exp(−2ign)=1. At n=1 it misses by more than .00088.
  The full forecast agrees within 6×10⁻¹². Without the interferometer the
  high-line probability is 1−|Z_A Z_B (1+C(n))|², verified within 2×10⁻¹¹.
* Resolve the two home lines immediately before B on **both** paths,
  then ignore the outcome. This destroys the excited-line interference.
  Every recorded C now has magnitude below 5×10⁻¹². Neither isolated
  transition probability has changed.
* Move both probes together for one count and use that joint reading in
  the quotient. This restores the mutual electric price. The magnitude
  exceeds .0736 in all cases, more than 100 times the sequential bound.

**Resolution.** For absolute error ε=10⁻⁸ per rate, an individual Z costs
at most 2√2 ε and the product less than 6ε. The product magnitude exceeds
.999. The error on a Fourier quotient is below 7ε and on the predicted
amplitude below 2ε by differentiation for p in [.00061,.00064].
The [neutral turn interval](turn_scale.md) and gap intervals give
|δΩ|<1.31×10⁻⁷ under the supplied search range 0 < g ≤ 1700π. This
transfers the same positive coupling and count convention from Level 202
and the Level 4 gap to this Level 1 guide. The finite search leaves
aliases outside that range untested. Weighting this by the mean delay (N−1)/2 and amplitude
below .00064 gives total error below .0000015 including both rate budgets.
This separates the strong responses. Resolving the smallest bins requires
greater precision. These are calculated accuracies, with no trial count
assumed. The receipt scales probabilities by 10¹². Scan order is +cos,
−cos,+sin,−sin. Each bright pair uses 1,−i.

## Why the low gap need not appear directly

On the [Level 4 holding stock](threshold_split.md), the packed word has
two lowers on the left cell and none on the right. The first transfer
has one in each cell. Holding turns, diagonal electric prices and bookings
that leave each cell's stock count unchanged at each holding exposure
preserve those sectors.
Thus those electric operations have **zero matrix element** between the
two lines. Inside the selected one-transfer block the four line positions
above its bottom are 0, Ω, Ω, 2Ω. A whole exchange on the join changes
cell counts and its absolute matrix element between the two lowest lines
exceeds .45 for all four fields. The earlier charge clock uses precisely
the access that the electric-only probe lacks.

The two tests distinguish an interaction mediated by one prepared charge
from a simultaneous electric price. Neither identifies that charge with
the lightest free charge of the law or derives a vacuum response. The
externally selected holding matching, routing, spectral preparation and
clock transfer matter. An onset of intrinsic running with calibrated
physical transfer remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.delayed_price"
.venv/bin/python -B -W error -m pytest -q --pyargs "$p.test_delayed_price"
~~~
