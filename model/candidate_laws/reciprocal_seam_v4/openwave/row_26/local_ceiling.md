# What a shared count forces at a quiet reference

**The two ends agree on each trial. Across trials their prediction gain measures the unresolved entropy.** If an independently calibrated budget for this information is concave under mixing preparations, one comparison on the negative side of a faithful blank suffices for the desired right derivative. An upper bound on the positive side alone can give the opposite sign. One outside holder's bit fails the two-sided saturation test.

[Joint responses](local_ceiling.json) · [Calculation](local_ceiling.py) · [Exact checks](test_local_ceiling.py) · [Class register](class_screen.md) · [Local survey test](blank_capacity.md)

## 2a · A shared answer through one sweep

Use the [nine named holders](nested_screen.json) and [prepared stationary singlets](nested_screen.md), Level 202 radius 3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. These are simulated follow-ups. Keep the equal charges, fixed exterior and unprobed turns. From before DG count the five local records, including waits, through DE and AB. Use fresh copies and retain every trial.

GHI and BFA each supply a terminal joint diagnostic in the same colour frame. Record the number k of doublets (names 0 or 1), their total spin j and the number X named 0. The spin here labels the common two-colour rotation. For two or three doublets, ask if their names lie in the symmetric subspace. Yes gives \(j=k/2\), no gives \(j=k/2-1\). For fewer doublets only yes is possible. This question commutes with X. The exterior independently reports \(Y=3-\#\{\text{zeros outside}\}\). The other end reports its count and C,D,E report their names. Both diagnostics preserve the totals, so \(Y=X\) on both comparisons. Keep X hidden from its own predictor until scoring. This is a common record of the preparation, without a claim of communication across the boundary.

Write \(J=(k,j)\). Inside each spin factor the singlet has a uniform magnetic label, hence \(X\mid J\) is uniform over the \(2j+1\) integers from \(k/2-j\) to \(k/2+j\). The test verifies equal effects on all 42 singlet columns by averaging permutations of the doublets. The diagnostic resolves a magnetic label that the logical class register omits. It does not measure the whole logical register. On separate copies let S be that register's entropy as in [the class balance](physical_balance.md). For any fixed exterior answer Y, including failures, define
\[
 Z=H(X\mid J),\qquad L=H(X\mid J,Y),\qquad
 I=I(X:Y\mid J)=Z-L.
\]
I is the reduction in optimal mean log loss on revealing Y. Z is affine because the conditional law is fixed. For the reduced triple \(\rho\),
\[
 S+I=\ln27-D(\rho\Vert\mathbf1/27)-L .
\]
Indeed the unresolved spin factors add exactly Z to S. At the common blank both reduced triples are uniform. The full exterior count gives \(L=0\) and equality. Thus \(S'=-Z'=-I'\) on every two-sided singlet direction there. A fixed zero-error decoder at this blank works throughout the 42-dimensional support. The positive effect of any decoding failure has zero mean on a faithful input and must vanish on its support.

## Two controls with the very same preparations

First omit j. Perfect count agreement still holds. The gain is now \(H(X\mid k)\), with blank conditional law \(\binom{k}{X}/2^k\). Write E for mean equal-pair count and T for all-equal probability in a [terminal word](free_switch.md), so the switch probability is \(w=E-5T\). The mean blank surprisal given all names equal, one repeated pair, or all distinct is respectively \(2\ln2,\,2\ln2-\ln3/3,\,\ln2\), by permutation of the three colour names. Therefore
\[
 dH(X\mid k)=(\ln2-\ln3/3)dE+(\ln3-2\ln2)dT,\qquad
 dZ=(2\ln2/3+\ln3/5)dE+(3\ln3/10)dw .
\]
A single gain \( (3\ln3/10)/(\ln(4/3)/5)=5.72826\ldots\) on count-only deviations passes **every** fixed-pair direction. Hold that gain for a different [steady change](singlet_modes.md). With F the sweep, use cosine \(((F+F^\dagger)/2-73\mathbf1/672)/42\) and sine \((F-F^\dagger)/(84i)\). The sine changes pairs while keeping w fixed.

| End | Cosine \(Z'\) | Sine \(Z'\) | Calibrated count-only minus Z, sine slope |
|---|---:|---:|---:|
| GHI | .00786475 | .02130689 | +.02691911 |
| BFA | .01227881 | .03449687 | +.04358332 |

Second keep j but reduce Y to D's zero-name bit for GHI, or C's for BFA. Let ± denote the cosine preparations at \(\pm1/16\). An independent concave budget B satisfying \(B_\pm\ge I_\pm\) must have
\[
 B_0-I_0\ge L_0-(L_++L_-)/2 .
\]
The right side is the mean conditional relative entropy of the two arms' posteriors of X against the blank posterior, weighted by each arm's frequencies of \((J,Y)\). Even its one bin \(k=3,2j=1,Y=\text{yes}\) proves strict slack. Let \(p_i\) be that bin's probability and \(r_i\) the conditional probability of \(X=1\) there, with \(X=2\) otherwise. Binary relative entropy has second derivative at least 4 in its first argument. The test verifies with rational rates
\[
 \sum_{i=\pm}p_i(r_i-r_0)^2 >
 \begin{cases}1.25\,10^{-7}&\text{GHI},\\7.88\,10^{-7}&\text{BFA}.\end{cases}
\]
These are ideal separations in nats. Experimental precision would need to resolve them. This rules out exact blank saturation for that restricted predictor and budget class.

## 2b · What an independent boundary survey would have to establish

Let \(B=\eta A-\beta V-c\) in independently calibrated units. If \(B\le I\) on a right ray with perfect decoding and equality at the blank, then \(S+B\le\ln27\) gives the [right-sided bound](SteadyBounds.lean) there. The more usual capacity inequality \(B\ge I\) on that ray gives \(S'+B'\ge0\) at a perfectly decoded, saturated blank. For example, the fixed score \(B=Z+\sigma(w-w_0)\), \(\sigma>0\), has a strict positive residual on the positive cosine drive at both ends. It is a control score, with no identification as area.

**A complementary preparation test.** Require B concave under unlabelled preparation mixtures, as for a mean of a fixed survey on a single copy, even one using all nine holders or their histories. Conditional entropy L is concave since ignoring the mixture label cannot improve prediction. Thus \(B-I=B-Z+L\) is concave. Write \(g=B-I\). At a perfectly decoded blank \(S'_0=-I'_0\). Just one comparison on the other side suffices for the desired sign,
\[
 g(-t_*)\ge g(0)\quad\Longrightarrow\quad
 S'_0+B'_+(0)=g'_+(0)\le [g(0)-g(-t_*)]/t_*\le0 .
\]
This can compare differences, without the offset c. In particular, require an upper budget \(B\ge I\) only on the negative arm and saturation at zero. For the sine drive at \(t_*=1/16\), the minimum \(B(-t_*)-B(0)\) is \(-.00133168\) at GHI and \(-.00215605\) at BFA, using perfect counts. Reversing this drive gives the **positive** targets of those magnitudes, which a constant survey fails.

**Both signs.** If g is nonnegative on a convex family and zero at its relative interior blank, it vanishes throughout by extending each segment past the blank. In particular, perfect count recovery forces \(B=Z\) throughout that family. For a local direction only its two bracketing preparations and the saturated blank are needed. This also works when B depends on the exterior. A nonlinear geometric fit needs its own concavity check.

For a quantitative test take \(\rho_0+tY_*\) on the nine holders with a traceless steady tangent \(\|Y_*\|_{\rm op}\le 2/42\). The [certified blank](nested_screen.md) exceeds \(\mathbf1/(6\cdot42)\) on the singlets, so both signs at \(t=1/12\) are positive preparations and every fixed outcome satisfies \(|P'_0|\le12P_0\). Require the capacity bound at these two endpoints. At blank slack \(\epsilon=B_0-I_0\), the two secants bound either one-sided slope of \(B-I\) in magnitude by \(12\epsilon\). Differentiating L weights each probability derivative by the nonnegative blank conditional surprisal, so \(|L'_0|\le12L_0\). With decoding error e, conditioning on failure gives \(L_0\le h_2(e)+e\ln3\) since X has at most four values. Hence
\[
 |S'_0+B'_0|\le12(\epsilon+h_2(e)+e\ln3).
\]
For other admissible brackets \(\pm t_*\) replace the secant coefficient by \(1/t_*\). Survey and decoder gains must stay fixed.

At independently fixed proper volume the left side tests \(|S'+\eta A'|\). No area, volume, mixing law for a physical survey or strength η is supplied by the colour records. The two ends do not implement the rest and boosted shrinking balls on the [same compact pulse](three_rims.md). Applying this test there would require that independent correspondence, matched volumes, and residual errors negligible compared with the fourth power of the ball radius. A one-sided preparation with no admissible negative continuation cannot use the two-sided argument.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.local_ceiling"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_ceiling"
~~~
