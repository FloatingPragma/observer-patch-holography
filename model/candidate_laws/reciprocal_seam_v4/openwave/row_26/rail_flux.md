# When extra electric circulation changes the work

**2a · The first three Q readings need a launch calibration.** In the
[BC work comparison](rail_work.md), hold the eleven charges and **all
ten starting tree fluxes** fixed. An added circulation changes the work
without changing any of those three signed readings. A fourth reading
at Q or a second at P distinguishes this pair.

[Extract and exact changes](rail_flux.json) · [Replay](rail_flux.py) ·
[Direct electric and magnetic updates](test_rail_flux.py)

Use the [registered taps and faces](../row_27/rail_match.md), Level 202
r3000, release `20261203-electric-seams-v1`, seed 2026120202, shot zero,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The archive supplies local registrations. These are exact follow-up
predictions with a prepared field. Set magnetic flux to zero, count
local field writes from launch and book B→C once just after write one.
Compare against the same fixed reference on both launches.

Put one positive colour each at A,C,E and a negative lower at D. Use
vacancies elsewhere. In thirds, AB, BC, CD and DE start at 1,1,2,−1.
The first launch has no other electric entries. For the second, add
the following oriented face boundaries with the indicated weights.
Each row gives its **unit** effect before weighting. Face indices are
zero-based in [the survey](../row_27/eleven_faces.json).

| Boundary | Weight | Q₁ | Q₂ | Q₃ | BC at launch | BC just before booking |
|---|---:|---:|---:|---:|---:|---:|
| 13 | 1 | 0 | 1/54 | 179/2916 | 0 | −1/9 |
| 14 | −1 | 0 | 1/54 | 167/2916 | 0 | 0 |
| Hexagon | −2 | 0 | 0 | 1/486 | 0 | 0 |

The hexagon goes through 1597177731, 1597177729, 1597176962,
1597176963, 1597176960, 1597177728 and back to the first. Each boundary
has zero divergence and misses the tree edges. The common booking adds
the same electric impulse δ = q(C)−q(B) = 1. By linearity it drops out
of the field difference. Both Q triples are (−1/6,−7/18,−211/486).
The quadratic work in units of χ is δ(E₀+E₁+δ) on BC, **5/2 versus
43/18**. The second launch changes Q₄ by 47/58320 and P₂ by 1/162.
For any other common placement the work difference is −δ/9. These
controls separate this circulation, without asserting uniqueness for
unknown fields. The additional flux lies outside the original calibrated
family.

## Why three boundaries suffice and two cannot

For oriented seam-by-face incidence C and diagonal area A let the
electric difference start at C f. Put M = A⁻¹ CᵀC/9. The registered
field step gives Eₙ = C fₙ with f₀ = f₋₁ = f and
fₙ₊₁ = (2I−M)fₙ−fₙ₋₁. The replay pulls each signed seam row back
through this recurrence. Each multiplication traces all opposite
boundary darts, so one more face crossing per write suffices. Missing
links join faces and both darts count towards area. No condition on
an artificial outer boundary enters the reported readings.

Restrict to sums of individual registered face boundaries at launch
with zero magnetic change. Equal starting flux on the tree equates
coefficients across six connected faces. Fewer than six terms must
therefore avoid them all. Among the remaining faces exactly 52 have
nonzero columns on (Q₁,Q₂,Q₃,BC₁). Every such column has a nonzero
Q triple. Dividing by its first nonzero Q entry makes the last entry
unique for each normalized triple. Thus any cancellation using one or
two faces also cancels BC₁, even with real weights. The exact signed
pair-sum test rules out three coefficients of magnitude one. The
example minimizes term count, then maximum absolute **integer**
coefficient. This says nothing about other initial magnetic fields or
other bases of loops.

## Even both receivers through write four can miss the work

Now allow arbitrary extra launch circulations with the same tree
entries. Let L₆ and L₇ denote the signed launch curls (CᵀE₀) on the
two faces of BC. These are −3 times their first integrated magnetic
fluxes, or −3Aᵢbᵢ if the observer reports the density bᵢ.
Consider the twelve differences

    P₀, Q₀, L₆, L₇, P₁, Q₁, P₂, Q₂, P₃, Q₃, P₄, Q₄.

Use the twelve individual face boundaries starting at the oriented
darts in `joint.darts` of the receipt. All avoid the tree. The matrix
with these inputs as columns is lower triangular with diagonal

    −1, −1, −1, −1, −2/9, −1/9, −4/243, −7/405,
    −2/729, 1/486, −1/6561, −1/26244.

Both the backward recurrence and a direct forward field replay verify
this minor. Thus the two curls can vary independently at **identical**
P and Q histories through four. To vary just one curl, prescribe a unit
change in that row and zero elsewhere, then solve down the triangle.
This gives rational weights, scalable to integers if needed. Since
18 ΔE₁(BC) = −ΔL₆ + 2ΔL₇, neither individual curl suffices, even with
both histories, for nonzero δ. A single calibrated measurement of the
weighted difference would suffice.

On matched copies with and without the BC booking, the same extra
flux cancels. The unit BC impulse couples to Q through face 6 alone
with area two, giving Q₂(on) − Q₂(off) = −δ/18. This fixes the current
but supplies neither missing curl. The [two incident readings](rail_work.md)
complete the work comparison with E₀(BC) known. The rank result
assumes the same placement and extra flux in the two copies and
places no bound on later records or other detectors.

From RER run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rail_flux`.
The receipt contains the 493 cyclic neighbour rows used. An optional
path to the original `strand_chart.json` re-extracts them after
checking the [registered digest](../row_27/rail_match.json).
