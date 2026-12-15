# Enlarging a pair to a triple with a public flag

**The same positive coefficient works when the pair stays uniform. A second launch on the same nine holders makes both logical entropy and angular area rise at fixed mean angular volume.** No positive coefficient balances that launch, even if the smaller region is chosen from any of the three pairs in advance.

[Calculation](angular_collar.py) · [Exact rates](angular_collar.json) · [Checks on complete colour words](test_angular_collar.py) · [Slope algebra in Lean](AngularCollar.lean) · [Angular measurements](angular_caps.md) · [Independent radius control](cap_family.md)

## 2a · What the observers keep

Use the [two-unit preparations](two_units.md) at the end of an unmonitored five-write sweep with waits. These are simulated follow-ups on Level 202, radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. For GHI select GH or GHI on each fresh trial by a public coin, independent of the source and all outcomes. Use BF or BFA at the other end. Changing the triple probability λ is the supplied collar control. Both sides know which region was selected before measuring. No pair measurement precedes a triple measurement on the same copy.

Both regions use the [same class convention](class_screen.md). Write \(S_i\) for the logical entropy at size i including block probabilities, \(Z_i\) for the mean \(\log d\) of the unresolved spin dimension. Use the continuous angular means \(a,w\) or their calibrated inversion, with dimension scores
\[
 a_d=d/(d+1),\qquad w_d=(32,48,58,65)_d/512,\quad d=1,2,3,4 .
\]
These refer to the two directions compared after recording. The direction samples themselves are separate diagnostics and do not enter the logical entropy. For each of \(a,w,Z\) use the flag-weighted mean. **Keep the flag once** in the logical entropy,
\[
 S=h(\lambda)+(1-\lambda)S_2+\lambda S_3
\]
with binary entropy h in nats. Since \(S_i+Z_i\le i\log3\),
\[
 S+Z\le h(\lambda)+(2+\lambda)\log3\le\log36 .
\]
At the uniform blank both bounds saturate for \(\lambda_0=27/(9+27)=3/4\), the unique weighting giving equal probability per full colour word. Thus \(S'=-Z'\) for two-sided variations, including changes of λ. If one conditions on the flag and drops h, the logical derivative instead gains \(\lambda'\log3\) at the blank. A separately randomized choice among pairs may be conditioned on throughout with its probabilities fixed.

## A collar that preserves the balance

At the blank the pair dimension weights are \((2,4,3,0)/9\). They equal \(8/9\) of the mixed-triple distribution plus \(1/9\) of the alternating one. Hence the [triple identity](AngularBalance.lean) \(Z=\alpha a+\beta w+c\) holds with exactly the same constants for the pair. Switching from pair to triple changes the three scores by
\[
 (\Delta a,\Delta w,\Delta Z)=(13/405,\ 25/3456,\ 2\log2/9).
\]
In particular the entropy of the collar cannot be ignored. For **any** singlet variation leaving the selected pair uniform, the identity survives at every flag weight. At \(w_0=455/4608\) the ceiling now gives \(S+\alpha a\le S_0+\alpha a_0\), with \(\alpha=20(75\log3-113\log2)/93>0\).

For each chosen source setting restore the blank mean exactly by setting
\[
 \lambda=(w_0-w_2)/(w_3-w_2)
\]
from separately calibrated rates, independent of the trial outcomes. The calculation checks both endpoints of each signed drive. The denominator stays positive and \(w_2<w_0<w_3\) in between by linearity. For the local ternary drive all three pair changes vanish. The derivatives per unit of that drive are
\[
 \lambda'=-339/400000,\qquad a'=31/4000000,\qquad Z'=\alpha a' .
\]
Here \(Z'\) is about \(6.78\,10^{-6}\) nats. These are derivatives at the blank, not finite entropy differences.

## A sign control with the same mean volume

Let o be the pair odd probability, measured as one minus twice the equal-name frequency in a shared basis. Its even and odd dimension distributions are respectively \((1,2,3,0)/6\) and \((1,2,0,0)/3\). Thus
\[
 Z_2-\alpha a_2-\beta w_2-c
 =\frac{3o-1}{2}\,\frac{2(67\log2-42\log3)}{279}.
\]
Only \(o=1/3\) makes this zero.

Mix two parts G binary and one part B binary, concealing the choice. Every \(o'\) in GH, GI, HI, BF, BA, FA is below \(-4\,10^{-5}\). A fixed randomization among pairs at either end retains this strict sign. The triple changes only its coefficient of \(\log2\). Per unit of that coefficient the triple shifts \((a,w)\) by \((13/90,25/768)\), parallel to the collar. Compensation therefore removes the entire triple contribution. The pair shifts per unit o are \((-5/72,-23/1536)\). Eliminating \(\lambda'\) gives
\[
 a'=-3o'/4000>0,\qquad
 Z'=\tfrac{20}{9}(75\log3-119\log2)\,a'<0
\]
since \(3^{75}<2^{119}\). So \(S'>0\) too. For the six choices \(S'\) ranges from \(6.09\,10^{-9}\) to \(2.14\,10^{-8}\) nats. The calculation uses exact preparation contrasts. It claims no such sampling precision.

## 2b · Scope

The shared flag enlarges the measured region probabilistically. Fixed **mean** angular volume allows different regions on different copies. This supplies no proper volume, physical boundary displacement or independent area calibration. The sign control tests this flag convention and these angular readings. A [survey of a movable physical rim](RimShift.lean) needs its own entropy change as well as its area and volume responses on the same material.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.angular_collar` from the repository root.
