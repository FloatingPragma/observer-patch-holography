# What happens to a neutral star at its first release?

**At the minimum sharp electric price, every preparation opens a gap
with probability .49999627 in one unbooked write.** This includes
coherent superpositions of centres and a colour singlet. At later ages
a sharp inequality compares the price just before a matching with the
chance of a gap just after it.

[Replay](star_release.py) · [Receipt](star_release.json) ·
[Tests](test_star_release.py) · [Exterior detection](../row_26/silent_stars.md)

## 2a · The terminal comparison

Use the [eleven homes](../row_04/rail_tag.md) GABCDEHJKLF, Level 202
r3000, seed 2026120202, shot zero, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
This is a simulated follow-up. Prepare one lower (−3 thirds), three
colours (+1 each) and seven vacancies with **zero exterior**. Hold
faces and repeat (AJ,DL,BC), (GA,BK,CD), (AB,DE), EH, EF. The homes
match continuing writes including waits. On separate copies at
writes 5n and 5n+1 compare signed charges and electric reports,
without intervening reads. Count every attempt. The four occupied
homes are disconnected precisely when fewer than three tree edges
join occupied endpoints. Zero charge identifies vacancy here because
there are no neutral uppers. A passive remote null alone cannot
distinguish these stars from empty.

Root the tree at the lower. Each cut carries in magnitude the
number k of positives beyond it. Write B = Σ k². Expanding the
square gives the sum of the three distances from the root in edges,
plus twice the common path length for each pair before it branches.
Thus B ≥ 3. Equality requires three immediate neighbours, possible
exactly at A, B, D and E. The minimum on a disconnected placement is 4,
attained by moving one positive a further edge without sharing any stem.
These are sharp **electric** readings B/108 in generator units.

## 1 · Why a gap opens

In the first matching the only positive that can enter a vacant seat
has one escape route. A concurrent central swap leaves the set of
occupied seats unchanged. The escaping positive is isolated exactly
when it hops.

| Negative centre | Escape | Central swap | Pr(still minimum) | Mean electric gain |
|---|---|---|---:|---:|
| A | BC | AJ | .25012115 | .04164896 |
| B | AJ | BC | .25012115 | .04164896 |
| D | BC | DL | .25012115 | .04164896 |
| E | DL | none | .50000373 | .00462960 |

Escape increases B by 1. A central swap takes the link magnitude
from 1 to 3 and increases B by 8. The [registered contacts](../../SPEC.md#the-local-comparison)
are disjoint, with hop rates

    p_j = (g sin ω_j / ω_j)²,   ω_j² = g² + (j/216)²,   g = π/4.

Hence the split rate is p₁, the simultaneous event costs 12 in B,
and a central swap alone costs 11. These last prices apply to this
one step from a star. Suppressing exchange while keeping the electric
term would give zero splits. In the actual step the expectation of
the matching generator is conserved, so the exchange contribution
falls by exactly the displayed electric gain. This does not imply
conservation of one fixed generator across different matchings.

The untouched homes G,K,E,H,F distinguish the four centres. Within
each centre the final charge order determines which hops occurred,
and their inverse recovers the initial colour assignment. Thus
distinct initial words have disjoint output supports. Writing S
for the minimum-price projector, D for disconnection and U for the
first matching gives the operator identity

    S U† D U S = p₁ S.

It holds with repeated colours, superpositions and an untouched
reference. A symmetric colour triple and the alternating determinant
give opposite permutation signs if independently tested in an agreed
colour frame. Their split rates coincide. The replay checks all
1,320 charge placements and the entire 24-dimensional entrance
space with one of each colour.

## A sharp comparison at every repeated appointment

For any input at 5n the connected-output projector C = U†(I−D)U
satisfies S C S = (1−p₁)S. The norm of S C is therefore √(1−p₁).
The largest eigenvalue of S+C is 1+‖S C‖, by forming the Gram
matrix of the two subspace inclusions. Its diagonal blocks are
identities and its off-diagonal block has norm ‖S C‖. Consequently

    Pr(B > 3 at 5n) + Pr(disconnected at 5n+1) ≥ 1−√(1−p₁) > .29289.

The constant is attained on the unrestricted sector at the pre-stop.
If only the mean electric reading is available, replacing the first
probability by ⟨B⟩−3 preserves the inequality. A tighter near-minimum
test uses δ = ⟨B⟩−3 ≤ p₁. The split rate is at least

    (√(p₁(1−δ)) − √((1−p₁)δ))².

Indeed take a purified input, and normalize its S projection to x.
The unit vector U†DUx/√p₁ has S part √p₁ x and orthogonal part
of length √(1−p₁). Its overlap with the input has magnitude at least
the displayed difference before squaring. Absolute errors ε on
each probability cost at most 2ε in the sum. No sampling precision
or physical time per write is assumed.

An opened gap can close again. This comparison establishes neither
permanent separation nor a bound state, a proton or neutron assignment,
or a physical rest energy. The three positive charges, the electric
coefficient and the exchange rate are declared inputs.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.star_release`.
