# Read the neutral order by asking only for the charge

**A receiver can tell whether the arm was turned before releasing
the donor.** With the four neutral pairs the lower returns to the
selected holder on 64.29% of launches. Turning the arm before
release gives 67.86%. Starting with a sharp product gives 71.43%.
The only material question during the test is which holder has
the lower. The detector uses coherent charge pulses and booked
permutations. Parking neutral exchange on its visits makes the
return certain for all three inputs.

[Detector and frequency check](charge_order.py) ·
[Returns](charge_order.json) · [Independent checks](test_charge_order.py) ·
[Two polynomial identities](Reading.lean) · [Replay](README.md#replay)

## 2a · Use the charge as the reference

Use the [donor and eight receivers](donor_turn.md) in this order.

    1557804867 1557804864 1557804352 1557804355 1557804354
    1557806465 1557806476 1557806470 1557806471

These are follow-up trials on the same Level 202 wiring, radius
7,904, seed 2026120202, release `20261203-electric-seams-v1`,
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the strict source, corrections, exterior, four alternating
electric settings and booked delivery of the lower to position 1.
Use the across pairs, the same pairs with the weak centre Z on
the eight receiving sites, or the sharp product. Here the donor
joins **immediately** after preparation. Count three sweeps of
[three continuing records each](donor_turn.md#2a--include-d-in-the-free-release),
including waits, with no intermediate kick.

Record the position i of the lower. Take j to its right except
at the right end, where j is to its left. Choose uniformly one
of the 28 pairs of places other than i. The next comparison
measures the effect of exchanging those two initial neutral
positions. The charge returns to i or goes to j. Record both.
The [receipt](charge_order.json) gives probabilities per launch
of the initial i and return there, in site order. All field prices
on the selected path enter every release visit. Bookings park
the release, and the detector supplies the local charge phases.

### How to exchange only on one arm

The charged visit on i,j in that order is the symmetric matrix

    U = [[a,h],[h,b]],     p = |h|².

Use the [local comparison](../../../SPEC.md#the-local-comparison)
with the measured electric readings and registered exchange rate.
The two sharp orders fix all electric readings by the tree rule.
Every neutral choice gives the same a,b,h for a given contact.
A sharp transfer on calibration copies reads p. Phases of U
are supplied from the local generator. The probability alone
would leave them undetermined.

1. Visit i,j once. The lower at i labels the reference route.
   The lower at j labels the other route. Keep them coherent.
2. To exchange j with k in the initial neutral order, transpose
   j and k by booked swaps. Apply two isolated visits on i,j,
   putting the phase −b/a on a lower at i between visits.
   Unitarity gives |a| = |b|. With the lower at i the two
   visits return it there with phase h²−ab. The off-diagonal
   cancels by [direct multiplication](Reading.lean). Undo this
   phase on a lower at i.
3. On the other route the lower is at k. The neutral pair at
   i,j undergoes exactly one swap because the odd part takes
   phase −i twice. Undo the two waiting phases on a lower at
   k. Transpose j and k back. This interchanges the original
   neutral labels at j and k on the second route only.
4. To exchange x and y both distinct from j, use j with x, y,
   x in succession. A transposition along a path always
   restores the intermediate labels. The signed electric writes
   telescope on every such booking. The detector uses four
   or eight release visits including the opening and closing
   visits. Compare clocks within each setting.
5. Apply the phase of a²/h² to a lower at j and visit i,j once
   more. Record whether i reports the lower. For a second
   quadrature multiply that phase by i, the imaginary unit.

Write vᵢ for the unnormalized neutral input at the first charge
report i, and π for the permutation of the initial neutral
positions on the second route. With the last extra phase ζ
of modulus one, the joint return probability is

    Rᵢ(ζ,π) = (1−β) ‖vᵢ‖² + β Re(ζ ⟨vᵢ|π|vᵢ⟩),
    β = 2p(1−p).

Indeed the return amplitudes before the final common phase
are (1−p)vᵢ and pζπvᵢ. On all nine sites p lies within .001
of 1/2 and is common at each field. The [test](test_charge_order.py)
checks the conditional step on both routes and every basis
input, 9 × 7 × 140 columns per field. For the changed law
suppress neutral-neutral exchange on the isolated detector
visits. All booked moves, charged turns and electric writes
remain. The return is certain for ζ = 1. This checks which
part of the detector reads the neutral order.

### What the return tells the holders

Sum over sites and average over the 28 choices with ζ = 1.
For the sum T₈ of all neutral transpositions, infer

    ⟨T₈⟩ = 28 [1 + (R−1)/β].

Keeping eight neutral seats in order while omitting the lower
shows why this question survives release. A lower hop preserves
the order, every neutral exchange commutes with T₈ and every
electric price depends only on the lower. This argument uses
the path. It does not impose that order on a junction.

| Preparation | Predicted T₈ mean | Measured mean, all fields | Return probability |
|---|---:|---:|---:|
| Four odd pairs | 8 | 8.000000 | .6428571 to .6428573 |
| Z on the arm | 10 | 10.000000 | .6785714 to .6785716 |
| Sharp product | 12 | 12.000000 | .7142857 to .7142859 |

For eight neutral sites, T₈ = J² + 8 with J the common
upper-vacancy label spin. Four odd pairs give zero total
spin. Z applies a relative sign at the displaced member of
one pair and an overall phase on the other three. This changes
that one pair to even, giving total spin one. The sharp product
has twelve equal pairs, hence expectation twelve. This last
value is a mixture over sectors. Allowed eigenvalues are
8, 10, 14, 20 and 28.

With absolute error 10⁻⁹ per calculated joint probability
and transfer probability, β exceeds .499 and changes by less
than 5 × 10⁻¹². The error on the reported mean is below
.0000006 including rounding. The first reading thus bounds
the weight outside the invariant sector by .0000003 on the
registered detector. The Z reading alone permits mixtures
averaging ten. These resolutions concern calculated probabilities
and exact phase controls. Sampled frequencies need counting
and phase errors.

## 1 · Could a clock merge two distinguishable charges?

The [nine-holder sweep](donor_turn.md#2a--include-d-in-the-free-release)
has simple frequencies at four uppers. Test a coarser clock
by admitting **any** spectral arc of chord diameter .0003.
This is a chosen resolution of approximately .0001 radians per
continuing count. Each band contains at most two lines. Compare
the charge probability at every site for each pair whose
chord fits. The last column gives the smallest, over the pairs,
of the largest site differences.

| Field | Pairs | Different T₈ | Both T₈ = 8 | Minimum contrast |
|---:|---:|---:|---:|---:|
| −1 | 13 | 13 | 0 | .016888 |
| −2 | 14 | 9 | 0 | .030035 |
| 0 | 16 | 12 | 0 | .034161 |
| −3 | 16 | 10 | 1 | .009713 |

The sole close pair in the four-pair sector has chord
.000086748. At holder 1557804355 the lower probabilities are
.177791 and .232265. A two-dimensional code wholly in this
band spans both lines, so its charge probability cannot be
constant on all inputs. This is a calculation of the readings
on those lines. The three-sweep trial measures the sector and
does not isolate either line in one shot.

The [reduced calculation](charge_order.py) checks reconstruction
and orthogonality residuals below 10⁻¹¹, minimum chord above
8 × 10⁻⁷, distance from the cutoff above 10⁻⁸ and chord to
the second subsequent line above .00035 in circular order.
Given the residual accuracy including the generators, the
line directions have vector error below .00002 by projection
off the isolated frequency. A contrast changes by less than
.00008. The [full 630-word comparison](test_charge_order.py)
agrees on all four minima within 10⁻⁷. The 59 pairs each
differ by over .0096 on at least one charge probability.

## 1 · A bound independent of clock resolution

Even away from stationary lines, the detector can distinguish
some two directions of **any pure two-dimensional code** at
this inventory by more than .005 in joint charge probability.
This permits choosing the input directions and detector settings
for the proposed code. It does not require the two directions
of a particular basis to differ on a sharp site question.

For each i the eight neutral labels form the 70-dimensional
permutation space of four-element subsets. A matrix commuting
with all permutations is constant on pairs of subsets with a
fixed intersection size. There are five such classes. The five
spectral projectors of T₈ span this commutant. Hence each block
is irreducible and the blocks are inequivalent. Otherwise a
proper invariant projector or an intertwiner would enlarge
the commutant. The swaps through j generate every permutation.

Let Bᵢᵣ map the two input columns into block r of dimension dᵣ
at i. Write G = B†B for one such block. For the three Pauli
differences σ of opposite input projections,

    Σσ ‖B σ B†‖²_F = (tr G)² + 2 det G ≥ (tr G)².

[Lean](Reading.lean) checks the scalar identity. For a given σ
and i, average the squared modulus of the permutation contrast
over the group. It equals the sum over r of ‖Bᵢᵣ σ Bᵢᵣ†‖²_F/dᵣ.
To see this, average the conjugates of each matrix unit. The
result commutes with every permutation and preserves the trace
in each block, so cross blocks vanish and diagonal blocks
become their normalized traces times identity. Expanding the
two factors of the squared modulus gives the formula.

Sum over i and σ. The block traces sum to two and the block
dimensions over the nine sites sum to 630. Cauchy–Schwarz
gives at least 4/630. For some site, input axis and permutation,
one real or imaginary quadrature differs by at least
√(4/(630 × 9 × 3 × 2)). Choose the better of opposite phases
to avoid cancellation by the first term of Rᵢ. Multiplication
by β > .499 gives the stated joint probability contrast.

This excludes a completely invisible qubit under these charge
interventions. It does not exclude spin with an observable
interaction. The bound assumes a code contained in the nine
holders at fixed inventory, with the same independent apparatus.
A record shared with additional active references, or a spatial
spin assignment relating different apparatus orientations,
requires a comparison including those records.
