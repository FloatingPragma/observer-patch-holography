# Where the energy arriving at Q came from

**2a · The Q signal is a redistribution.** After one field write the
receiving face gains energy as the probability p of a nonzero answer
increases. The same is true of every nonconstant decreasing weighting
of the first three face shells about Q. Centre those weights on either
face incident to BK and the sign reverses. The full energy is constant.

[All four ledgers](q_profile.json) · [Calculation](q_profile.py) ·
[Independent flux, sign and preparation checks](test_q_profile.py) ·
[Source and receiver](q_release.md)

Use the same simulated follow-up on the Level 202 r3000 chart,
release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
A, B, C, D compare their terminal stock and flux words after BC then
AB and CD together. Every branch continues from this sharp handoff
with zero magnetic flux and charges held. Count the next matched free
field write on each holder's records. Field readings are in thirds.
Throughout, energy uses the specified action unit χ=1/108.

## Close the local balance first

Each face team records signed electric values E and E′ on its rim
and the intervening magnetic value b′. In the [local energy convention](face_balance.md),
write z=b′/(3A), where A is the face weight. The new energy in units
of χ is the sum of half the rim electric squares, b′²/A and the mixed
term −z curl E′. The outward energy through a dart toward a face
with value w is (E+E′)(z+w)/2 in those units. Opposite readings cancel.
The calculation checks storage change plus outward flow separately
on every face for every word.

The receipt lists the 19 faces with storage and the 34 links with
electric readings, omitting zero rows. A face key is its first
lexicographic directed boundary link. Add 1597170000 to each short
address. Each four-vector follows AD, AC, BD, BC. The headers give
the integer multipliers. Both faces of every initially active link
and the neighbours of those faces are present. Only the former can
acquire magnetic flux in this write, so this covers the whole signal
for a blank exterior. Each word begins and ends with **16χ** in
the field. This excludes preparation, material switching and readout.

The launch weights are ((1−p)/2,p/2,p/2,(1−p)/2). All derivatives
below are with respect to p in units of **χ/81**. The electric,
magnetic and mixed contributions sum separately to −96, +72, +24.
The mixed term is essential. Only the ten sides of the weight-two
sending face 7412/7456 carry a changing mean flow. AB and CD each
supply 34. Each of the other eight sides carries 2 outward. Q's
receiver shares two of those sides. The resulting changes are

| Faces identified by a directed side | Change per face |
|---|---:|
| Sender, 7412→7456 | +52 |
| Q receiver, 7456→7412 | +4 |
| ED, AJ, EF, 7415→F, J→7456 | +2 |
| BK | −32 |
| KB | −34 |

BK and KB each bound a different six-sided face. The positive and
negative totals are **+66 and −66**. These are signed changes of
positive energies. The closed sum is zero. A common static field
offset, independent of the word, does not affect these slopes under
the same linear update. Indeed the mean input field is independent
of p, so both cross and offset terms in each quadratic expectation
have zero derivative. Moving the balancing stock from E to L tests
this while changing the absolute answer.

## Which regional readings follow?

For any fixed weights between zero and one, the sharp bounds are
−66 and +66, attained on the two sign sets. For a radial comparison
use the minimum number of face crossings from the named face,
counting each neighbour once. All nonzero changes lie within two
crossings of each centre.

| Centre | Shell 0 | Shell 1 | Shell 2 | Range for 1 ≥ w₀ ≥ w₁ ≥ w₂ ≥ 0 |
|---|---:|---:|---:|---:|
| Q receiver | 4 | 56 | −60 | [0,60] |
| BK | −32 | 20 | 12 | [−32,0] |
| KB | −34 | 22 | 12 | [−34,0] |

With cumulative sums a,b through shells zero and one the response is
a(w₀−w₁)+b(w₁−w₂). This proves the strict signs for any nonconstant
triple and the bounds by step weights. The conclusion concerns a
specified comparison of neighbouring records. Applying a spatial
ball kernel requires an independent map to physical radii, a clock
and a stress calibration. The field graph supplies none of those
identifications by itself.

## A control invisible at the first Q stop

In terminal word order, energies of Q and its immediate neighbours
are (447,807,695,815)χ/162. Change the launch so the four weights are
(¼,p/2,p/2,¾−p) for ¼ ≤ p ≤ ¾. This is a supplied alternative
preparation, outside the original two-word launch. Prepare the inverse
image under the same two material writes of a vector with these square
roots and the corresponding fluxes. The test propagates the resulting
six-word input forward normally. No operation depends on the outcome.

Every Q₁ rate agrees, including both signs. Even the derivative of
H(Q₂|Q₁) at p=½ stays −ln 2, since the hidden binary split is fair
there and its own entropy derivative vanishes. Yet the regional slope
is now **−32 instead of +60**. Q₂ decides the extra premise. The
unconditional rates of 2/81 and 0 should be equal on the original
launch. On the alternative their difference is p−½. Errors below
1/81 per second reading suffice to classify the two. This is a test
of the regional inference from a local detector, without a second
energy or gravity law.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_profile`
from the repository root.
