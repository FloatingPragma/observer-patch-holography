# A changing phase response at a fixed receiver

**2a · Observer measurements.** At A's tenth record the responses to
opposite pulse phases change in different proportions as F's group goes
from the low to the high preparation. A common change of gain fails.
Changing the receiver's colour ray alone gives the same angular profile
at every stop.

Use fresh copies of the [nine-holder singlet](../row_26/nested_screen.md)
and the [one-ray protocol](singlet_tag.md). This is a simulated follow-up,
Level 202 radius 3000, release `20261203-electric-seams-v1`, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
H or F applies \(e^{i\theta P}\) along one colour ray before DG, preserving
the incoming correlations. Three or nine positive \(\pi/6\) bookings in
preparation implement \(+\pi/2\) or \(-\pi/2\). Supply the settings,
aligned ray tests and matching of the release events. Count continuing
records including waits. Ask I on record 3 or 8, or A on record 5 or 10.
There is no intermediate measurement. Subtract a matched no-pulse
probability at each setting. Its ideal value is \(1/3\).

## What changes

For any single-site receiver ray \(Q\) at a given stop and preparation,
the exact pass probability has the form
\[
 p(Q)-1/3=\frac{3\operatorname{tr}(PQ)-1}{2}
  \left[E(1-\cos\theta)+O\sin\theta\right].
\]
Every common colour rotation preserving \(P\) leaves both the pulsed
input and the subsequent exchanges invariant. The receiver therefore
has one weight on \(P\) and a common weight on the two orthogonal colours.
This gives the angular factor even for later visits. The two phase terms
follow by splitting the initial amplitudes into the ray and its complement.
Only their cross term changes under the pulse. For example, if the overlaps
are \(1\) and \(0\), the second excess is always minus half the first.
The sign of the whole profile can reverse at zero gain.

Use \(Q=P\). For each row \(t=-1/8,+1/8\) read the two columns
\(E+O,E-O\) at opposite phases. At A10 the [predicted table](singlet_phase.json) is

| Drive | +π/2 | −π/2 |
|---|---:|---:|
| −1/8 | .00762436 | −.00668357 |
| +1/8 | .00769843 | −.00569937 |

A fixed pair of pulse responses scaled by any one factor per preparation
has determinant zero, even allowing separate fixed gains per column.
At first contact I3 and A5 give exactly this null result, with \(O=0\).
The receiver is idle until its next contact. At the next contact each
path breaks that factorization.

| Readout | Determinant | Error bound at \(10^{-4}\) | Change of \(\arg(E+iO)\) |
|---|---:|---:|---:|
| I8 | +.000004224 | .000006219 | −.008629 rad |
| A10 | +.000007999 | .000002791 | −.082457 rad |

The phase angles require calibrated relative gains. The nonzero determinant
only needs them stable up to the separable scaling above. For absolute
errors \(\epsilon\) per blank-subtracted entry, the determinant error is
at most \(\epsilon\sum|\text{entry}|+2\epsilon^2\). The stated tolerance
resolves A10. I8 needs tighter bounds, for instance \(5\times10^{-5}\).
These are requirements on the records, without a finite trial claim.

**One phase also suffices with two stops.** Keep only \(+\pi/2\) and
use the first and second receiver contacts as columns. The determinants
are \(-1.1941\times10^{-5}\) at I and \(+1.0704\times10^{-5}\) at A.
At the same tolerance the errors are below \(2.78\times10^{-6}\) and
\(1.70\times10^{-6}\), respectively. A single nonzero tabulated response
per preparation cannot reject an arbitrary signed amplitude.

**2b · Shared timing.** Both drives have their first nonzero replies on
the same receiver records, and the second readings require exactly one
more sweep. The preparation changes how the two amplitudes interfere
under the same turns. Thus even a resolved change of pulse phase response
or relative strengths across visits can occur with the same contact
timing. A gain varying jointly with preparation and setting can also
defeat the comparison. Neither an optical frequency standard, a proper
time delay nor a spatial bearing follows from these colour profiles.

[Calculation](singlet_phase.py) · [Direct blank and pulse replay on all
1,680 balanced words, with all twelve receiver settings](test_singlet_phase.py).
From the repository root run
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.singlet_phase`.
