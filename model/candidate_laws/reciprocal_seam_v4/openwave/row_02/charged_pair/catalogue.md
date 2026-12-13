# Which readings distinguish equal inertias in the Level 202 catalogue?

**Two isolated readings on each contact predict the later charge and
relative energy in all 36 published comparisons.** Reversing the
electric slope on the first pair preserves the transfer probability
and the positive inertial coefficient inferred on its two-count
continuation. It fails both later tests in every case.

[Observer calculation](catalogue.py) · [Results and hashes](catalogue.json) · [Independent replay](test_catalogue.py) · [Catalogue](https://ldc.floatingpragma.ai/v4/catalogue.html) · [Reproduction](README.md#replay)

## Sources and holders

Use [Bernhard’s issuer index](../../rest_reference/energy_index.md)
for release `20261203-electric-seams-v1`, Level 202 radius 13,952,
seed 2026120202, shot zero, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [eligibility scan](../../rest_reference/eligible.md) identifies
164,592 distinct issuers A with a strict partner H and a vacant booked
neighbour B. They have six preparation classes. Use both gate
settings separately in each class. Three launches per setting give
36 comparisons. The same twelve simulated panels serve all the
addresses. The archive supplies the initial reports and order.
No archive entry supplies a later charge frequency or absolute mass.

Use the same fresh, isolated copies as the
[neutral-order experiment](../../rest_reference/neutral_order.md).
Each holder counts continuing reports from release, waits included.
A sweep visits both contacts once in their registered order. Keep
the other recordings and outer fields fixed. The detector input
on each separate A-to-leaf comparison is the pair of probabilities
for crossing and odd exchange with the lower initially at A. The
only other inputs to the forecast are which end has the lower in
the sharp launch and which visit comes first. The calibration file
puts the first charge-bearing comparison first. Undo this permutation
when A–B goes first and the lower starts at H.

## Reconstruct the two visits

When the lower starts at A the first column of the isolated
[turn](opening.md#a-point-source-on-five-cells) gives transfer p and
odd probability O = 1/2−rp. For the registered short branch recover

    r = (1/2−O)/p,    w = asin √(p(1+r²)),
    g = w/√(1+r²),    d = gr.

This uses no electric field value or supplied exchange rate in the
inversion. The calculation checks the resulting rate against a
window around π/4. The geometry and functional form of the visits
are supplied. In particular v4 uses the same exchange rate for
upper and vacancy when the lower is absent. The two charged
readings alone cannot determine this neutral turn.
The inferred positive inverse curvature
2|r|√(1/p−r²) is even in d. It refers to repeating this contact
in an alternating guide. A three-holder preparation need not have
a single such dispersion.

In the six orders of lower, upper and vacancy write Pⱼ for the
lower at leaf j, and Sⱼ for the matching of A and j including its
electric write. Set the electric price with the lower at A to zero.
Placing the lower at j increases the electric cost by 2dⱼ.
The reconstructed generator on visit j is therefore

    V = 2d_H P_H + 2d_B P_B,
    Hⱼ = V + gⱼ(I−Sⱼ).

Include both electric terms on *each* visit. Multiply the two
exponentials in the actual order. At count ten apply the fifth
power of this sweep and sum the two probabilities with lower at A.
For the energy use the [bounded sweep action](../../consensus/three_way.md)
K and report the mean above its lowest line. Compare the sharp
arrangement and its coherent combinations with the right cyclic
permutation, using relative phases +i and −i.

## What the public records check

For issuer 1442341204 the partners H and B are 1442341236 and
1442341207. These are the gate-zero results in radians per sweep
and probabilities. The observed energy intervals below are rounded
outward.

| Launch | Predicted excess | Inferred from sign ports | Predicted lower at A | Simulated fraction at A |
| --- | ---: | ---: | ---: | ---: |
| Sharp | 1.591132 | 1.59053 to 1.59189 | .713423 | .713417 |
| Plus | 1.787521 | 1.78682 to 1.78818 | .556155 | .556141 |
| Minus | 1.240742 | 1.24006 to 1.24143 | .379663 | .379643 |

The calculation uses the [reported port intervals and separate
binary counts](../../consensus/three_way.json) for scoring only.
Across all panels the predicted intervals fit inside the published
bands with margins above .00051 radians and .000098 probability.
The sign-port energy inversions already assume the source's bounded
lines. These are consistency checks on one simulator. The count-ten
address is a separate measurement from the energy ports. This is
a retrospective test on published data.

Change only the field setting on A–H, replacing the outward value
h when the lower is at A by −3−h. Keep both arms' labels,
the ordering and all writes. This changes d_H to −d_H and leaves
both inferred inertias unchanged. Every excess misses by more than
.02645 radians and every count-ten probability by more than .00538
after including both error allowances. The [test](test_catalogue.py)
replays the changed field with the original six-word sector.
The same reasoning would not resolve a common price per stock.
It adds an identity term on both visits, shifting the whole bounded
window and the lowest line equally. A species name, absolute price
and conversion to physical energy remain unset.

## Error bounds

Allow 10⁻⁹ absolute error per calculated calibration probability.
Propagate intervals through the short-branch inversion. For maximum
interval diameters G and D of the two rates and two half-detunings,
the visit perturbation is at most 2(G+D). The electric projectors
are disjoint and the swap term has norm two. Integrating between
the two Hermitian generators bounds the change in each visit by
that same amount. The sweep error is at most ε = 4(G+D) plus
10⁻¹⁰ for numerical evaluation. Telescoping the fifth power
bounds the probability error by 10ε.

The reader checks |g−π/4| ≤ .001 and |d| ≤ .05 on each contact.
After subtracting π/4 each generator has norm at most
π/4 + .002 + .1 < .9. The product rotated by i thus has angles
within 1.8 of zero. For instance follow a unit eigenvector of
the product through both continuous turns. Its path on the real
unit sphere has length at most 1.8 and ends at that vector times
the eigenphase. This fixes the log branch about π/2 within the
stated energy convention.

For the rotated sweep W the Cayley transform i(W−I)(W+I)⁻¹ changes
by at most ε/(2 cos²(.9)), using the resolvent identity. Recover
the centred action by twice the operator arctangent. The latter
has Lipschitz bound one on Hermitian inputs. Integrate the mean of
X(I±itX)⁻¹ over t from 0 to 1. In a difference of these integrands
the change of X lies between two resolvents of norm at most one.
The recovered action changes by at most ε/cos²(.9). Allow this
twice for the mean and the lowest line, with a final 10⁻¹⁰
numerical allowance on both reported quantities. The tests also
exercise all sixteen corners of each four-probability box.
