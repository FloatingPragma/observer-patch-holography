# Three homes compare the same surface displacements

**The six returns disagree by two writes on one home clock.** Every transmitter, mirror and directed displacement contributes once on each side of the comparison. Any delay fixed by one of those labels cancels. Moving an identical interval to a different part of the screen still changes the earliest return.

[Measurements](three_homes.json) · [Calculation](three_homes.py) · [Direct step replay](test_three_homes.py) · [Clock proof](ThreeHomes.lean) · [Paired survey](../row_26/paired_screen.md) · [Independent curvature comparisons](three_rank.md)

## 2a · Pick marks that can resolve both surface directions

Use the [induced contacts](../row_26/screen_patch.py) from Level 202 r3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [first response](mark_fields.md) has rank two at 756 marks. Exclude the one touching the unknown exterior. This leaves 755 marks and 4,884 paired placements. These are prepared follow-ups using a stationary registration, independent signed impulses and a common visit convention. The original history supplies the contacts. It contains no such pulse timings.

At each eligible centre, try the eight orientations of the three orthogonal displacements of lengths \(\sqrt3,1,1\) along the registered axes. For each two vectors x and y require the [two comparison placements](../row_26/screen_curvature.md) \(x+y,-(x+y)/2\). This gives 140 choices for the three perpendicular planes. Add a fourth vector W to a corner of the box with signed components \((\pm\sqrt3,\pm1,\pm1)\). Demand the same checks on all six planes and 17 distinct reports. Thirteen layouts qualify. Take the lexicographically first report list. The selection uses availability and local response rank, before comparing times. The six-return comparison below was chosen after examining the transfers.

The origin and four stations are reports 2381, 3744, 1500, 2382 and 5417. Their offsets are zero and

\[
 X=(-\sqrt3,0,0),\quad Y=(0,1,0),\quad Z=(0,0,1),\quad W=(-\sqrt3,-1,-1).
\]

Together with the twelve checks these require 22 distinct surface marks and 46 paired chords. The distances for this new layout come from the registered port counts. The original five optical columns do not directly measure all these new chords.

## How far does the timing test go?

Use the [signed field intervention](mark_fields.md) on each leg. Give each participating station one continuing write per field step. An immediate turn and a signed launch on matched copies remove the steady background. For each distinct leg use all three outward slots at both ends. The largest magnitude at the first nonzero step is at least \(4/19683\) across all 50 distinct nontrivial legs. Common endpoints have zero separation by identity. Every first signal arrives in one to five steps. The independent recurrence reaches these answers before any effect of the exterior.

In detail, if C is the seam by face incidence and A the diagonal of face weights, start each signed flux column p at the selected incidence row transposed. Measure the receiver's incidence against \(A^{-1}p/3\). Until a nonzero answer, advance the leading term by \(p\mapsto-C^\top C A^{-1}p/9\). At each first hit every lower power already gave zero. The full field update checks this reduction.

**Can a whole flight time simply replace a length?** Try the sum of the two squared first-arrival counts as paired squared distance, up to a common factor. On XY, XZ, XW, YZ, YW, ZW respectively the two blank closure tests give

| Test | XY | XZ | XW | YZ | YW | ZW |
|---|---:|---:|---:|---:|---:|---:|
| L | 4 | 1 | 8 | 0 | 2 | −1 |
| J | −4 | −4 | −2 | 0 | −4 | −4 |

Only YZ gives both required zeros. These are absolute blank discrepancies. A curvature observation would require the **changes** in calibrated geodesic lengths with a measured source. The six ideal geometric directions are independent. For a reader summing squared terminal ranges the original layout has an [additional dependence](three_rank.md).

## 2b · Can direction and station delays account for the difference?

D, E and F each time two reflected impulses from their own launch to the first signed return. A, B and C reflect. Prefix each of the following labels with 159715.

| Home | Mirror | Directed counts from home | Home intervals | First outward coefficient |
|---|---|---|---:|---:|
| D 8639 | A 8435 | (2,0,−2) | 4 | −1/27 |
| D 8639 | B 8443 | (0,2,−2) | 4 | 1/27 |
| E 8626 | C 8446 | (0,2,−2) | 4 | 1/27 |
| E 8626 | A 8435 | (1,1,−2) | 4 | 1/54 |
| F 8629 | B 8443 | (1,1,−2) | 2 | 1/6 |
| F 8629 | C 8446 | (2,0,−2) | 4 | −1/27 |

Keep home slot 2 and mirror slot 0. Repeat with mirror slot 1 throughout. Both give the same six intervals. The first return coefficient is the square of the outward coefficient. The weakest is 1/2916, so an absolute contrast error below 1/5832 separates it from zero. This is a precision requirement for these ideal calculations. On FB the two apertures share a merged face. A signed response arrives after a single step. On EA the same vector crosses disjoint face supports and needs two.

Suppose each home i has a constant positive duration \(c_i\) per write. Suppose \(c_i t_{ij}\) equals an arbitrary home delay, a mirror delay and a common function of the directed displacement added together. The function can be anisotropic. Each term cancels in

\[
 c_D(t_{DA}-t_{DB})+c_E(t_{EC}-t_{EA})+c_F(t_{FB}-t_{FC}).
\]

The measured value is \(-2c_F\). No common time origin or rate is required. With possible errors of at most ε writes per interval the model needs \(\epsilon\ge c_F/(c_D+c_E+c_F)\). For equal rates exactly one third of a write is necessary and sufficient. Without rate bounds there is no uniform positive margin.

Six is minimal for such a nonzero linear cancellation with injective positions, distinct home and mirror roles and an arbitrary common function of the full vector. Each used vertex needs at least two edges to cancel its own delay. Below six edges a simple bipartite support then has to be a four-cycle with alternating coefficients. Matching either positive displacement to a negative one would identify two distinct mirrors or two distinct homes. The [four-return test](mark_fields.md) instead assumes dependence on length alone.

This rules out one interpretation of first returns in this registration. Dependence on the intervening contacts, a spatially varying wave response and a different clock or aperture observable remain possible. The two-write difference already occurs on the blank. It gives no evidence of gravitational time dilation.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.three_homes` at the repository root.
