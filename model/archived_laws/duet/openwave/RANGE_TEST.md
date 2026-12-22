# Does the measured dipole work follow inverse range?

**2a and conditional 2b.** Under an equal mixture of the six shortest native paths from 0 to 13, the reversed-probe work comparison recovers the real-flow Green dipole. At the first interior shell its zero-mean potential is \(1/4\); at the second it is \(1/12\). Two independently specified interpretations of the contact bearings give different held-out ratios.

[Executable](range_test.py) · [Receipt](range_test.json) · [Dipole measurements](DIPOLE.md). Run from reverse-engineering-reality:

~~~sh
.venv/bin/python -m model.candidate_laws.duet.openwave.range_test
~~~

## The independent current reconstruction

The measured signed history carries a positive deviation from 0 to the recorded terminal 13. Its change of load assigns the positive terminal 13 and negative opening offset 0 in the dipole equation. The work reader can test the surviving field after strict cancellation. This dictionary does not require an enduring physical source at 13. Enumerate shortest paths using only the native contacts, and select each of the six with equal weight. This is an ensemble choice specified before reading work. The dipole reader separately verifies that the six matched source-only shortest histories have equal native lottery weights. The conditioned ensemble is distinct from the unrestricted trajectory distribution. Every selected integer flow is face-stable.

For each path let \(e\) denote its signed seam records. In the [work comparison](FIELD.md), matched probe signs \(t=\pm1\) with the same incoming field give gain \(f=-t\) in the lower-home-oriented seam dictionary. The paid odd-transfer cost is \(W_t=1-2te\). The normalized work contrast \((W_{-1}-W_{+1})/4\) gives \(e\). The second probe uses the same incoming ledger. Undoing an earlier probe's own change would be a separate refund.

The [dipole reader](dipole.py) supplies the native work potentials. Independently, the equal path average has exactly
\[
D\bar e=\delta_{13}-\delta_0,\qquad C^\top\bar e=0 .
\]
Integrating the averaged edge comparison, including all loop checks and choosing zero average potential, gives the shell profile
\[
U=(7/12,\ 1/4,\ 1/12,\ -1/12,\ -1/4,\ -7/12)
\]
at contact distances 0 through 5 from 13. It coincides with the dipole reader's work values. For a divergence-free change \(j\), the averaged current has \(\langle\bar e,j\rangle=0\), so it is the minimum real-squared-flow current for this source and offset. Independently, the [GREEN.md](GREEN.md) resistance readings give \(U_i=(R_{i0}-R_{i13})/2\), which reproduces all six values exactly. The real average leaves the individual paid integer paths intact.

## Held inverse-range prediction

Use the [native bearing calibration](../geometry/ball.py#L17), reconstructed from reported contact addresses on the separate settled-pulse history. No dipole work enters those bearing vectors. The leading triplet gives unit directions \(n_i\), with \(n_0=-n_{13}\). Their cosines with \(n_{13}\) are \(1,\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1\) across the six contact shells.

**Flat chord hypothesis.** Supply a common physical spacing scale for chord lengths. Write \(r_+=|n_i-n_{13}|\), \(r_-=|n_i-n_0|\). A unit flat point dipole would give a potential up to scale
\[
U_\mathrm{flat}=A(1/r_+-1/r_-).
\]
Fix \(A\) once on shell 1. On shell 2 the ratio of inverse-chord differences then gives exactly \(1-1/\sqrt2\).

**Round \(K=1\) hypothesis.** Alternatively, interpret the directions as points on an equatorial two-sphere in a unit-curvature three-sphere. Let \(\theta=\arccos(n_i\cdot n_{13})\) be the proper radial arc in curvature units. The radial area is \(4\pi\sin^2\theta\). Constant flux between an antipodal point source and sink requires \(\sin^2\theta\,U'=\text{constant}\) away from the poles, hence \(U_\mathrm{round}=B\cot\theta\) after fixing the antisymmetric zero. Fix \(B\) on shell 1. The held shell-2 ratio is then exactly \(1/\sqrt{10}\).

| Comparison | Normalized shell-2/shell-1 ratio | Predicted shell-2 work after calibration on shell 1 |
|---|---:|---:|
| Native matched work | 1/3 = .333333 | .083333 |
| Flat chord point dipole | .292893 | .073223 |
| Round \(K=1\) point dipole | .316228 | .079057 |

The deviations from the native held work are .010110 and .004276, respectively. Shell 3 has the reflected sign of shell 2; shell 4 is the reflected calibration shell. Both point-source formulas are singular at either source centre, so the finite centre records are excluded from the fit. Interpreting the recorded terminal and opening offset as enduring point sources is an additional conditional identification. No additional finite-core constant is fitted.

These exact conditional discrepancies concern two given interpretations of the measured bearings and the normalized work. In Duet neither chord nor great-circle range has an independent physical clock-and-ruler calibration. The round radial area factor is an assumed geometry in this comparison, and extended sources can change the point-source predictions. OW-20 still requires the same excitation's separately ranged physical potential or force and the independent charge and coupling calibration.
