# A return at observer 0 predicts a reversed encounter

**2a · No price formula or choice of phase branch is needed.** Three
sets of return frequencies at observer 0 predict the same **0.249880716**
positive frequency at 1557806862. This cross-check uses a previously
calculated target, held out of the inverse.

[Reader](reverse.py) · [Intervals](reverse.json) · [Checks](test_reverse.py)

**2b · Match the electric setting.** Use the [seven receivers](../world/README.md)
of v5 Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The opening supplies the names and contacts. The two releases are
fresh, on different isolated paths with matched local visits.

Select every [outward path and field](../action/hidden_price.md) whose
third link starts at −1 in thirds. Use the **registered** field, rather
than inferring it from a quadratic action. At 1597151118 start label 5
among three 1s. At visits one to three ask whether the tag is home,
with the [six specified histories](../action/return_kernel.md#the-observer-comparison)
on separate copies. Each earlier recorded miss retains coherence away
from home. Every attempt counts. The four-site unitary and ordered
contacts give the third transmission $h=D_4/(p^3q^2)$ from those
frequencies, by the [Gram determinant identity](../action/return_kernel.md#eliminate-the-unobserved-homes).
No fourth reading or other probe setting enters the calculation.

## Why reverse it?

The tag moving right takes order 51 to 15. The third field increases
by $1-(-3)=4$, from −1 to 3. The [quartet](REACTION.md) at
1557806848, 1557806851, 1557806850, 1557806862 has half its weight in
4444 and half in the alternating positive triple followed by 5.
After two contacts the latter still has a positive at the third site.
Its next exchange takes order 15 to 51 for colour 1, and takes the
field from 3 to −1. In a two-order unitary the off-diagonal entries
have equal squared magnitude by row and column normalization.
Transfer that block up to phases across the two releases, with equal
exposure and no spectator effect on transmission. Thus the final
probability of **colour 1** is $h/6$. Equal transmission for all three
positive colours gives $h/2$ for **charge +1 third**. The 4444 arm
cannot contribute. No interference between inventories is required.

| Contacts | Outward fields | Opening words | Prediction $h/2$ |
|---|---|---:|---:|
| 3, 0, 2 | 0, 0, −1 | 144 | .249880614 to .249880818 |
| 3, 0, 2 | 3, 0, −1 | 50 | .249880590 to .249880841 |
| 10, 12, 15 | 0, −4, −1 | 44 | .249880608 to .249880823 |

The table counts distinct supported opening words separately for each
path. The intervals allow absolute errors of $10^{-9}$ per computed
input frequency. Direct release gives .083293572 for each colour.
Using the same first two fields but starting the last link at zero
instead gives at most .249523258. Even with .0001 additional error
on the terminal rate these predictions are disjoint.

**Controls and scope.** The checks replay the six input settings,
both directions on the single link, and a synthetic unitary with
independent phases. Suppressing only 25 ↔ 52 exchanges would leave
the calibration unchanged but give $h/3$ for positive charge. Equal
colour response is a testable hypothesis here. These rates require
the specified preparation, field matching and common contact rule.
The probe resolution is unchanged. The [charge offset](REACTION.md)
still cancels within each order pair. No mass assignment follows.

From RER run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.baryons.reverse`.
