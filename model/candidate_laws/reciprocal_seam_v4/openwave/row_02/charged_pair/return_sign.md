# Which sign comes back with the charge?

**The same received charge gives a negative exchange signal with
its parked reference and a positive one with a vacancy.** Turning
the weak code on the received pair also reverses the sign.
The reference correlation measured after flight predicts the result
using charge probabilities alone at the junction.

[Experiment](return_sign.py) · [Joint probabilities](return_sign.json) ·
[Independent calculation](test_return_sign.py) · [Replay](README.md#replay)

## 2a · Use two strict openings

Take the [Level 202 path](level_202.md), release
`20261203-electric-seams-v1`, seed 2026120202, radius 7,904,
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The [camera](../../../../reciprocal_seam/openwave/row_04/phase-aperture.json)
reports two openings with words 24 and 18 and an outward change
of −3 at the first address of each pair.

| First | Second | Priority | Lower after correction |
|---:|---:|---:|---:|
| 1557804866 | 1557804867 | 18 | 1557804867 |
| 1557804865 | 1557804876 | 5 | 1557804865 |

Use fresh preparations on those contacts. Keep all four outcomes
at each opening. At the second opening reserve 1557804876 for
the upper. Move its former positive compensator to the next
available site and rebalance the exterior. The nine path readings
and the first source field stay fixed. The second incoming reading
is 4. After the booked correction it is 1. Hold that upper and link
outside all later operations. Their charge and electric price are
common to every alternative. This reproduces the corrected inputs
to the [clock and push](level_202.md#2a--repeat-the-weighing-on-the-measured-contact-order)
with a second physical preparation of the pushing charge.

Keep the charged launch, all waits and the reference at 1557804866.
After 25 two-count sweeps, read the lower line at 1557806470–1557806471.
On a miss score zero. On a hit preserve the companion and use
whole transpositions on the tree to place the returned lower at C
and its companion at A. Every intermediate label is restored.
The former lower position now has the vacancy from C.

| Contact | Holder | Stock |
|---|---:|---|
| C | 1557804867 | returned lower |
| A | 1557804864 | received neutral |
| B | 1557804866 | reference |
| D | 1557804865 | second lower |

All charges and oriented electric readings now agree across three
choices. Apply the choice after the hit on independent copies.

1. Keep the two neutral seats as received.
2. Apply the [central action of the weak code](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L619)
   on C and A. Use the supplied phase −1 on a weak single and +1
   on a vacancy. The combined phase is −1 with a vacancy at A and
   +1 with an upper there. This tests that particular assignment
   of a full turn. It supplies no calibration of a spatial rotation.
3. Swap B with the known vacancy at the former lower position.
   Keep the displaced reference isolated.

Use the [eight-contact exchange comparison](fork.md#isolate-a-permutation-with-two-more-contacts).
C books A B D A B D B A, one isolated visit per continuing count.
These are supplied bookings. The priority order of free visits
here would start with B. Retain the prices of every waiting link.
Pulse the lower at C, A and C after visits 1, 4 and 5 respectively.
For each seventh root z, count joint probability R(z) per original
launch for a hit followed by lowers at both C and D.

## 1 · A prediction from the receiver, before the exchange

Let p be the hit probability and q the probability of hit and odd
against the reference. On additional copies record a and b, the
joint probabilities of a hit and an upper at A or B respectively.
There is at most one upper on these two seats. The three joint odd
weights are

    q,     a + b − q,     a/2.

The weak turn exchanges even and odd on the one-upper pair. Two
vacancies are even throughout. With a fresh vacancy at B only an
upper at A can contribute and it gives equal probabilities.

Average R(z) times z⁻³ to get H. Only the two extreme routes in
the [route count](Reading.lean) contribute. Their relative neutral
permutation is the swap of A and B. Use the calibrated plus product
H₊ with the three *outward* readings at C in order A,B,D. Include
the reversed orientation of both the reference link and CD.
Thus for joint odd weight w the predicted H/(p H₊) is 1−2w/p.
In particular q from the earlier flight suffices for the first
prediction. No sign is fitted to any return.

| Preparation | Received | Weak turn | Fresh vacancy |
|---|---:|---:|---:|
| −1 | −.831041 | .960901 | .537081 |
| −2 | −.834775 | .960822 | .536137 |
| 0 | −.827393 | .961198 | .536031 |
| −3 | −.838670 | .960958 | .533168 |
| All path links zero | −.073606 | .597736 | .557788 |

Every row has p > .062 and |H₊| > .0077. With 10⁻⁹ absolute
error per simulated probability the harmonic has at most that
error. Dividing by p |H₊| and including the denominator error
gives less than .000003 on the ratio for exact contact calibration.
The three odds predictions have error below .000001 including
the p denominator. The displayed signs are resolved. Finite
event counts need separate uncertainties.

The simulation follows the received mixture and all 54 junction
words. Independently propagate the six charge placements, once
for each neutral sign. In the odd sector use the ordering sign
for hopping across the other lower, and pay 2g extra on two
neutral ends. The weighted sums agree on all 140 probabilities
including a control halving the eight exchange gains. That
control changes a return probability by over .24 for each
alternating setting and over .029 on the zero guide.

## What this rules out

A scalar −1 on the received two-site input would leave every
return probability unchanged. The weak centre fails that test.
The charge-sensitive reader can see the change even though the
turn leaves initial charge and field answers intact.

### One word tests every size of the same code

The [one-cell charge average](../../../../reciprocal_seam/openwave/premises/spin_and_exchange/README.md)
can be replaced here by a single half-turn test. Use the same
calibrated chart on every stock in the measured region. Compose
the registered vertex turns 2, 6, 6 in that order. The
[exact product](test_return_sign.py) acts by diag(1,−1,−1) on
the colour block and −iX on the two weak labels, where X
interchanges upper and lower. The certificate's port map squares
to identity. The vacancy is fixed and the weak determinant
on the double is one. Squaring the code action gives the weak
centre used above.

Allow arbitrary entanglement, additional records unchanged by
the full turn, and permutations of the sites within the region.
For c colours, d doubles, l lowers and u uppers, charge in thirds
before and after this word and the sign of its square are

    Q = c − 3d − 3l,     Q′ = c − 3d − 3u,     Z = (−1)^(l+u).

Thus Z is negative exactly when Q′−Q is 3 modulo 6.
[Lean](Reading.lean) checks this parity identity for arbitrary
counts. In particular a minus sign requires a change of at least
one unit of charge. The initial charge, the final charge pulled
back by the word and Z are diagonal in the same counting basis.
The identity therefore holds on their joint projections, including
for coherent inputs and after tracing out passive references.

On matched copies let ε and ε′ bound the probabilities of missing
the same charge window before and after the word. Take the window
width strictly below one unit. The minus projection has weight at
most ε+ε′ by the union bound. This also bounds the dark probability
of a balanced path comparison of the square against identity,
since the dark operator is (I−Z)/2. An exact charge-preserving
doublet with scalar full turn −1 is impossible for this action,
even with more cells.

On the hit at C,A the predicted charge-changing fraction is
1−a/p. This is precisely the fresh-vacancy ratio in the table.
The calculation tests the proposed code action. No unbalanced
charge-changing half-turn was executed on the closed electric tree.
A physical operation that also moves compensating charge across
the cut, changes the charge reader or gives another part of the
record its own full-turn sign requires a separate analysis.

### Independent neutral inputs

For independent neutral outputs with density matrices X and Y
the ratio is tr(XY) ≥ 0, by the swap identity. It is at least
1/2 for two identical independent qubits. Mixing product
preparations preserves the nonnegative bound. A negative ratio
on this instrument therefore requires a nonseparable neutral
comparison. Here that resource comes from the prepared odd pair.
The [filled junction](../../../../reciprocal_seam/openwave/row_07/filled_junction/README.md)
uses a different centre and experiment. This test follows the
signal from the weighed preparation through reception. It
does not establish a statistics sign for two identical free
electrons or exclude other records of spatial spin.
