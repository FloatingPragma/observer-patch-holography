# Two conserved totals recover two early entropy slopes

**2a · Field records at writes 3 and 4 predict the variances at Q₁
and R₂.** At the uniform four-word reference they also predict both
entropy derivatives, even when the two signs have unequal changes.
A word-dependent exterior can defeat this inference while preserving
both early answers and every individual total energy.

[Exact readings](q_conserved.json) · [Replay](q_conserved.py) ·
[Checks](test_q_conserved.py) · [Finite algebra](QTransport.lean)

## A later comparison

Use the [sharp release](q_release.md) on Level 202 r3000, shot 0,
seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Repeat independently on a common
background and keep every pair. Hold charges after closure. Count
free field writes on the matched records of the face teams.

Subtract signed fields between copies at each write n to give Fₙ.
With χ = 1/108 use the [centred field action](q_action.md) including
the mixed term. The teams report

    U = H*(Fₙ),      L = H*(Fₙ₊₁ − Fₙ).

The two arguments obey the same linear free update. Each total is
therefore conserved, with its own [local flux](face_balance.md).
At n = 3 the teams need only writes 3 and 4. The calculation checks
both sides of every live input edge and of every nonzero difference
at the last stop. It replays DE on the 123-face chart. For the other
[eight settings](q_weights.md) it checks the early answers and verifies
that all words have the same added launch field within each setting.
This cancels exactly before propagation.

[Q and R](q_overlap.md) report trits X and Y using their calibrated
centres and spacings 2/9 and 2/81 at their first informative writes.
On AD, AC, BD, BC the letters are (0,1,−1,0) and (1,0,0,−1).
Write x,y for the respective differences between copies. At closure
only AB and CD differ, by a = −2(x+y), b = 2(y−x). Magnetic input
differences vanish. Thus U/χ = a²+b². In the first time difference
the electric square cancels the mixed term since ΔE = CᵀΔz,
z the magnetic reading divided by three times the face weight.
The remaining sum of squared curls divided by nine times each
weight uses two outer unit faces and one common weight-two face,

    L/χ = (a²+b²)/9 + (a+b)²/18.

Hence L − U/9 equals 18 times the [first receiving energy](q_variance.md)
of the difference field. The independent late sums give

| Pair | U/χ | L/χ | x² | y² |
|---|---:|---:|---:|---:|
| AD or BC with AC or BD | 16 | 8/3 | 1 | 1 |
| AD with BC | 32 | 32/9 | 0 | 4 |
| AC with BD | 32 | 64/9 | 4 | 0 |
| Same word | 0 | 0 | 0 | 0 |

Recover x² = (9L−U)/(8χ), y² = (2U−9L)/(8χ). Errors at most χ/3
on each total give errors at most 11/24 in the reconstructed squares,
enough to round correctly on this code. This is a tolerance on the
whole calibrated sum.

## Two independent copies

Let V_U and V_L be half the means of U and L, including repeats.
Put T = V_U/(8χ), S = 9V_L/(8χ). The [pair identity](QTransport.lean)
gives V = Var(X) = S−T and Var(Y) = 2T−S for any word probabilities.
At the uniform reference each trit has probabilities (¼,½,¼).
Its [entropy derivative](q_variance.md) is ln 2 times the change of
its variance. On the balanced family with outer Q probability p,
T = 1 and S = 1+p. The second total distinguishes the opposite slopes
even when the first stays fixed. Neither total recovers a sign bias.

**Control.** In the 174χ setting correlate an extra unit circulation
around 1597177748→1597177751 with AD alone. This is a supplied
change of handoff. It preserves Gauss sums and avoids all material
contacts. Five zeros and a −3 on the oriented rim become five ones
and a −2, preserving the squared sum. All four Q₁ and R₂ answers
are unchanged. Yet AD versus BC now gives (U,L)/χ = (38,427/54)
and the formula for x² would give 199/48 instead of zero.
A common exterior, however large, cancels under the fixed linear law.

**2b · Scope.** The two positive conserved totals give a calibrated
comparison of records. The subtracted scores need only be nonnegative
on the tested code. Identifying a physical stress, proper region and
clock still requires independent evidence. The [range bound](q_radius.md)
continues to apply to the original balanced redistribution.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_conserved`
from the repository root.
