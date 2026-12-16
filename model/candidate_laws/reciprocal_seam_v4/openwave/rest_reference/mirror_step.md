# A spatial price step on one contact

**2a · The same middle holders can check the neutral contribution independently.**
Subtract two charged transfers and predict a neutral transfer on a fresh copy.
On both paths the registered predictions give zero extra step. A planted
.004 radian upper step is recovered. A common rest price still cancels.

[Reader](mirror_step.py) · [Receipt](mirror_step.json) · [Tests](test_mirror_step.py)

## Existing charge data

Use the two [electrical paths](electric_gap.md), release
`20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`, Level 202
r13952, seed 2026120202, shot 0. The receipt checks the shared manifest
and the registered dynamics digest. The archive supplies the paths.
The readings below are simulated follow-ups.

In [six-count occupancy](occupancy_gap.md) take only the native boxes
for the first crossing price a. If the electric part reverses under
f ↦ −3−f and an added spatial step is the same on all four settings,
average the prices in each mirror pair and intersect the two intervals.
The result in radians per continuing write is

| Receiver | Compatible lower step above vacancy |
|---|---:|
| 1370751981 | [−1.641, +1.619] × 10⁻⁶ |
| 1370965884 | [−2.040, +1.366] × 10⁻⁶ |

These inherit the simultaneous count allowance and the supplied symmetric
price inversion. They bound a common residual within that family. A general
site potential could also distort the other five prices and invalidate the
inversion. The following direct check needs only the first contact.

## One write, with a held third preparation

On each path use the first middle visit, with both outer holders waiting.
Write L for lower, U for neutral upper and V for vacancy. Read the
following four seats from left to right. Fluxes follow path order.

| Trial | Seats | Initial fluxes |
|---|---|---|
| Original | LLVV | 0, f, 0 |
| LV | LLVU | 0, f, 0 |
| LU | LLUV | 0, f, 0 |
| UV | LUVL | 0, f+3, 3 |

The last three have identical inventory. Moving the spectator lower in
UV requires both indicated flux updates. At fixed f the exterior agrees
in all four arms. Different f use separately balanced preparations.

At the first continuing write, count transfer of the middle left label
to the receiver with probability p. On separate copies read the odd
sign of the full middle exchange, including the flux write, with
probability o. Both count all attempts. Starting from a sharp order,
conservation of the one active generator gives the diagonal difference

    Δ = 2g (1/2 − o)/p,     g = π/4.

The receipt lists [p, o, Δ]. For spatial steps l and u of L and U above
vacancy, independent of the partner and setting, the three Δ values are
e(f)+l, e(f)+l−u and u with e(f)=(2f+3)/36. The difference LV minus LU
predicts UV even at a single f. Mirroring also isolates l. Incorrectly
pairing −1 and −3 instead produces a false native step −1/36.

These are new ideal rates. Only a synthetic sensitivity control adds
.010 for L and .004 for U at the receiver. It returns mirror means
.010, .006 and .004. With exact g, p>.49 and |Δ|<.1, absolute errors
ε=10⁻⁵ per probability change each estimate by at most
(2g+.1)ε/(.49−ε)<.0000342. Allow three such errors for the held check.

**Limit.** A shift common to each stock at all holders multiplies
each arm by an unobserved phase, even if inventories differ between
copies. To infer a rest price from a step one would need an independently
measured nonzero difference of proper exposure, a law coupling the price
to that exposure and control of other site potentials. Counting the
same write with waits supplies none of these. See the
[load argument](../row_02/split_clock.md#can-repeated-openings-fix-the-common-price).

Replay from the repository root with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.mirror_step`.
