# A charge gap that predicts motion on the same guide

**Observer 1950 resolves a gap of .00024559023 to .00024559034 radians
per continuing count on two electric preparations.** It is the price
of the packed word above the lowest separated charge and deficit,
with all link costs included. One contact from the packed word gives
the detector access to both lines. The gap predicts the inertia and
the moving phase of both arms together. It changes by a factor of
about nine on the other two preparations.

[Experiment](gap.py) · [Reader](gap_meter.py) · [Charge reports](gap.json) ·
[Joint motion](gap_motion.py) · [Motion reports](gap_motion.json) ·
[Controls](test_gap.py) · [Collider replay](gap.mjs) · [Algebra](Gap.lean)

## 2a · What the holders compare

Use the [formation apparatus](formation.md#one-contact-supplies-both-alternatives)
on its 16 named holders, including the strict source at 1951–1948,
all four repair records, the 24 exterior colours and the parked upper.
The Level 4 archive supplies the contacts and priorities, release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256
`bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
These are simulated follow-ups. The quoted resolution is an allowance
of 10⁻⁹ per calculated terminal probability. There is no sampling claim.

Number the path from zero. The packed word has eight lowers on the
left and eight vacancies on the right. From left to right its fifteen
electric readings in thirds alternate f and −3−f **including the join**.
Route the compensating writes as in [formation](formation.py). At f = 0
the final write at 1951–1948 is zero. The sparse exterior omits it.
Both reciprocal reports must agree. Each holder counts continuing
records after the launch, including waits. The alignment, selected
contacts and coherent controls are supplied.

1. Make one isolated contact at 1951–1950. The packed alternative
   and the transfer interfere. A sharp question on another copy
   distinguishes a deficit on the left and one added lower on the
   right by their charge. Each arm has four cells of two holders.
2. Count positions outwards from the join on each arm. Transpose
   position zero with any of 0, 2, 4, 6 on each arm by booked whole
   swaps. Each transposition uses the path out and back, restoring
   the intermediate labels. Carry all electric writes. This leaves
   the packed word unchanged. The two selected cells are separated
   by one to thirteen intervening links between their inner sites.
3. For each continuing count visit **all eight within-cell contacts**
   together. Keep the electric price of the seven other links.
   This holding instrument repeats the first matching. For motion
   the second matching also runs, with the central exchange isolated.
4. Undo both transpositions, pulse the lower at 1950 by 1, −1, −i or i,
   repeat the central contact and ask for the charge at 1950.
   Use [the unconditional quadrature](formation.md#read-the-return-at-1950)
   Z = R(1) − R(−1) + i[R(−i) − R(i)]. Misses and second transfers
   enter the four probabilities. The cross term requires both changes
   back on the selected sites. Recording the alternative removes it.

All 16 placements give the same four probabilities at each reported
delay mixture within 2 × 10⁻¹⁰. The receipt stores their common bank
once. The [Collider check](gap.mjs) recomputes every placement from
native neighbours, reciprocal writes and WebAssembly exchange columns.

## 1 · Which lines can lie below the packed word?

The following result concerns the holding instrument. It covers every
arrangement of eight lowers on the 16 holders with this exterior.
In units of radians per count put

    g = π/4,    d = (2f+3)/72,    w = √(g²+d²),    h = w−g.

One transfer raises every link in its interval by three thirds.
On a cell with one displaced site, moving the change from the inner
to the outer position costs 2d. The exchange contributes g on the
diagonal and −g off it. The lower line lies h below the mean of the
two sharp electric prices. The alternating links between the two cells
cancel the sum of those two mean changes. Thus the four transfer
frequencies relative to packed are −2h, 2g, 2g and 2g+2w.
The lowest eigenray holds its charge probabilities at every count.
The sharp transfer has weight ((1+d/w)/2)² on it, above .22 in
each case. No eigenray is supplied at launch.

**Check all other occupations.** Work inwards from either outer
boundary. On the left count missing lowers, on the right count added
lowers. The numbers agree at the join. Let r be the cumulative number
before a cell, t the number in it. The electric price change of a
within-cell link crossed s times is 2ds + s(s−1)/12. On a between-cell
link replace d by −d. Assign half of each intervening price to each
neighbouring cell. The two halves at the join sum to the full price.

| t | Least contribution including both half links |
|---:|---:|
| 0 | r(r−1)/6 |
| 1 | r²/6 − h(r), with h(r) = √(g²+(d+r/12)²)−g |
| 2 | r(r+1)/6 + 1/12 |

For t = 1 average the two electric prices at s = r and r+1
and subtract the shift from diagonalizing the contact. For t = 2
the inner link carries r+1. These local eigenvalues add because
the active pairs are disjoint and every inactive price is fixed
within a block of cell occupancies.

For all four settings h(0) < 1/600 and h(r) ≤ h(0)+r/12 by the
triangle inequality. In units of 1/600 the three rows are therefore
bounded below by 100r(r−1), 100r²−50r−1 and 100r(r+1)+50.
Starting at zero, a lower bound for the accumulated sum is 0 at
r = 0, −1 at r = 1 and 48 at r ≥ 2. [Lean](Gap.lean) checks the
electric cancellation, the induction for arbitrary path lengths
and the algebra relating the two clocks. The spectral and detector
premises are given here.

Two or more transfers therefore cost at least .16 above packed.
One transfer has exactly one mixed cell on each side and every
other contribution vanishes. Zero transfers gives just packed.
An independent [enumeration](test_gap.py) diagonalizes the mixed
contacts in all 1,107 blocks and counts 12,870 lines including
multiplicity. The first 16 are at −2h, then comes packed at zero,
then a single line at 1/6. This is a gap above a **degenerate**
ground space on the given matching. The closure under the holding
contacts does not imply stability under arbitrary changes of schedule.

## 2a · Measure the gap without a tuned phase

On a sharp isolated transfer at 1950–1938 record transfer p and
exchange-odd probability o on separate copies. The [catalogue
inversion](catalogue.md) gives d/g = (1/2−o)/p by conservation of
the contact mean, and sin² w = p(1+(d/g)²) on the short branch.
Assume the same registered rotation across like contacts.
This predicts 2h = 2d²/(w+g). The signed clock test uses neither
of those probabilities to centre its frequency window.

Mix the four terminal probabilities over the sum of six independent
uniform choices from zero through three. Repeat with one and 512
additional counts. Each line at angle x acquires the sixth power of
the average of exp(−ijx) for j from zero to three. For .785 < g < .786
and .785 < w < .787 the two unwanted frequencies are within .006
of π/2 and π respectively. The average has modulus
|cos(x/2) cos x|, giving leakage below 10⁻¹² after six factors.
The lowest line has measured contrast above .20. Its phase advances
because the transfer lies **below** packed.

For measured quadratures X and Y at the first and last stops use
arg(Y/X)/512. The one-count phase must give the same lift inside
±π/512. Each quadrature has complex error below 3 × 10⁻⁹ from the
four rate errors. Add the leakage, sum the two arcsines of error
over measured magnitude, allow 10⁻¹¹ for phase arithmetic and divide
by the lag. These bounds assume the indicated line windows. A common
shift of the packed alternative relative to all transferred lines
can be tested within that short branch. The other lines must remain
in the rejection windows.

| f | Gap per count | Inertia predicted from gap and gain | Independent inertia |
|---:|---:|---:|---:|
| −1, −2 | .00024559023 to .00024559034 | 2.00013414 to 2.00013419 | 2.00013414 to 2.00013420 |
| 0, −3 | .00220893211 to .00220893222 | 2.00120352 to 2.00120356 | 2.00120351 to 2.00120357 |

Subtracting the local prediction leaves less than 2.4 × 10⁻¹⁰
radians per count in magnitude on each setting. This uses the
registered two-order rotation and measured slopes. The [Level 1
shape bound](../pair_limit.md) uses different hypotheses.

* **Matched alternative.** Add .0002 radians on every active equal
  pair during holding. This retains the alphabet, routing, label
  symmetry, writes, isolated mixed-contact calibration and every
  sharp placement probability. Packed pays on eight pairs and the
  transfer on six. The clock gives .00064559023 to .00064559033
  for f = −1. Halving the exchange instead changes a one-count
  probability by more than .29 on each field.
* **Electric balance.** Use −1 on the join in place of −2 at
  f = −1. The signed shift takes the line outside the calibrated
  long-delay window. The one-count check rejects the lift.
* **Inventory.** Add .237 radians per lower per count. All eight
  lowers are present in both alternatives, so the quadratures
  survive unchanged. The experiment distinguishes a relative
  charge cost from a per-stock energy zero.

## 2a · Release both arms and retain the other sign

Run the two [formation matchings](formation.md#weigh-the-same-lower-in-the-interior)
in order. A sweep takes two continuing counts. The independent
inertia in the table comes from the four receiving-arm transfers
with the donor held. The unit is sweeps per squared two-holder cell.

For a separate joint test, transpose the two changes at launch
to positions i,j from zero through five. After one sweep bring
positions a,b from the central cell (2 or 3) to the join. Measure
Z for each of the 144 choices. Dividing by the opening Z gives
the complex transfer matrix elements relative to packed, with the
bridge included. Each central output has all predecessors on these
three cells per arm. Sum inputs of like parity with weights

    exp(iK (floor(i/2)+floor(j/2)−2)).

This gives the four by four action for equal outward cell phases
on the repeated interior. The [receipt](gap_motion.json) indexes
every raw quartet in input-major order, then output order, with
the second index varying fastest. The nine choices of K are
different readings of the same matrix data.

For each arm the normalized contact at zero pitch is repeated
twice. Its half trace after the two visits is cos(2w). At K,
only the two crossing products change, giving

    p = (g sin(w)/w)²,     cos A(K) = cos(2w) + p(1−cos K).
    Inverse curvature at zero = sin(2w)/p.

The lower arm phase cost is 2g+2d−A(K) per sweep. Add two arms
and the two-count wait −4d. The packed price above this line per
count is **A(K)−2g**. At zero this is exactly the held gap, so
the local gain and the held reading predict the moving comparison
with w = g + gap/2. The two mixed branches have phase π per sweep.
The upper pair wraps to the opposite sign near zero. The measured
eigenphases distinguish both signs. At K = ±.02 on the first two
settings the positive reading is .00014489 to .00014631 per count.
It crosses zero before |K| = .5. The continuous lower-arm branch
fixes the sign through the crossing.

With |Z at opening| above .99 each ratio has error below 6.1 × 10⁻⁹.
Nine terms per entry give matrix norm error below 2.2 × 10⁻⁷.
The [reader](gap_motion.py) checks a unitary Schur basis and
reconstruction to 10⁻¹¹, with off-diagonal norm below 5 × 10⁻⁷.
In that basis the exact unitary is within 7.3 × 10⁻⁷ of the
diagonal, including the basis error. Along the straight interpolation
each eigenvalue stays within this distance of a diagonal entry by
the diagonal resolvent bound. The two isolated disks near the origin
of phase each retain one line. The error in half the angle is below
7 × 10⁻⁷. The tests also compare every matrix against two direct
local rotations with the full bridge wait.

**Finite ends matter.** On the actual eight sites of each arm the
[delayed charge test](formation.md#joint-test-on-fresh-copies)
resolves a lower stationary transfer. Its price below packed is
.00044497 to .00044500 per count on the first two settings and
.00399685 to .00399689 on the other two. The receipt gives the
signed angles per sweep. These modes carry more than .007 of
the transfer weight. The interior result concerns motion with
complete predecessors. It cannot replace this finite minimum.

## 2a · Does the negative exchange sign select a different mass?

**The charge clock predicts the sign at a separate fork.** The odd
preparation adds π/2 per count to the price of the packed reference.
The transferred arm has exactly the same motion in both comparisons.
The [calculation](gap_sign.py), [reports](gap_sign.json) and
[operator tests](test_gap_sign.py) use the same four settings and
the nearest pair of cells. This follow-up keeps the neutral upper.

Use the [fork preparation](fork.md#can-this-same-law-produce-the-minus-sign)
with D = 1949, C = 1951, A = 1950, B = 1948 and E = 1938.
Compare two fresh copies. On the first use the eight fork visits.
On the second exchange B with E before the launch, restoring the
other labels and writes. This presents the same pair of neutral
seats at A and E that the first apparatus sees at A and B. B waits.
Use the C–A launch and terminal detector around n simultaneous
C–D and A–E visits. A reads the four unconditional charge rates.

Let s be the expectation of the swap on the selected neutral seats.
Use the even input for the reference Z₊. In the transferred arm each
cell has one lower. Every return restores the neutral labels to
their original order, and both neutral types give the same electric
writes. In the packed arm the neutral pair is free to exchange.
Its even part costs zero, its odd part 2g. Conjugation of the
packed amplitude in the charge quadrature therefore gives

    Z(n) = Z₊(n) [(1+s)/2 + iⁿ (1−s)/2].

At one count take real minus imaginary part of Z/Z₊ to predict
the real ratio H/H₊ in the [fork test](fork.md). The measured
|Z₊| exceeds .46. With the stated rate allowance the ratio error
is below 1.31 × 10⁻⁸ and the sign error below 2 × 10⁻⁸. The seven
fork rates have |H₊| above .0077, giving error below 1.31 × 10⁻⁷
at the stated calibration. Separate preparations give the following
values on all four fields.

| Input on the original seats | Charge prediction | Fork ratio |
|---|---:|---:|
| Even | 1 | 1 |
| Odd | −1 | −1 |
| Quarter turn or sharp upper at B | 0 | 0 |
| Odd presented on AE or BE | .5 | .5 |

For the pure odd input rotate the terminal pulse by −π/2 for
each delay count before the same six delay averages. At f = −1
the lifted price is 1.57104191703 to 1.57104191713 radians per
count. The one-count complex comparison checks this reference
rotation independently. Suppressing neutral-neutral exchange
during the hold leaves the transferred amplitudes unchanged and
makes all six charge banks agree with the even bank at one count.
The coherent test checks the three by three effect, including
off-diagonal entries, at seven stops. Thus the price increment
can be located in the reference even when the exchange sign is
negative. This control says nothing about other dressed signals.

## Which mass interpretation fails?

Let a and b be the measured increases in lower-branch energy per
arm per sweep from rest to K = .5 and K = n/2. The common bridge
and any constant price cancel. Both arms have the same dispersion,
so divide the joint change by two. With E the proposed single-arm
rest energy, an exact relation (E+a)² = E²+c²K² and the second
pitch require

    E = (b²−n²a²) / (2(n²a−b)).

| f | Required E at n = 2 | Required E at n = 3 |
|---:|---:|---:|
| −1, −2 | 1.48251 to 1.48422 | 1.46725 to 1.46790 |
| 0, −3 | 1.47613 to 1.47782 | 1.45935 to 1.46000 |

Both directions give disjoint intervals after propagating the
matrix errors. No common speed or constant offset fits this
square-root assignment with momentum proportional to cell phase.
This tests that reading on the specified band. A different momentum
reader or a long-wavelength approximation needs its own calibration.

The gap compares a transfer and a deficit together. The measured
price of the intervening links participates in it. Assigning half
to a single free electron requires an independent physical
identification. The [fork](fork.md) also distinguishes exchange
signs across neutral preparations. A [calibrated source with a
blank](../../rest_reference/stress.md) would supply a different
measurement. The [six-holder source comparisons](../../row_26/six_radii.md)
have [no such optical calibration](../../row_27/six_beams.md) on
their tested geometry. Neither species identity nor a laboratory
conversion follows from the present records.
