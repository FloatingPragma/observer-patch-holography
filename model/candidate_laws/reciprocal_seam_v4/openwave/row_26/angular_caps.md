# A fixed-volume entropy maximum from two reported directions

**Starting at the uniform triple reference within the prepared singlets, an increase of logical entropy at fixed mean cap volume forces the mean cap area down.** Both means come from reports of relative spin direction. A change in the frequency of seeing different caps on a fixed sphere already explains this result. To identify physical curvature, compare the same round boundary with independent clocks and light.

[Angular probabilities](angular_caps.json) · [Detector](angular_caps.py) · [Checks](test_angular_caps.py) · [Finite algebra in Lean](AngularBalance.lean) · [Direct entropy and scope control](spin_control.md) · [Changing the cut](cap_family.md)

## What each side writes

Use the [nine holders and their reference](nested_screen.md) at Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts come from the archive. The singlet preparations, repeating calendar and measurements are simulated follow-ups. From the mark before DG each participant counts five continuing writes including waits. Match contacts DG, GH, GI with BC, CD with BF, then DE with AB. GHI and its complement compare on one set of trials. BFA and its complement use fresh copies. No synchronization of clock origins is needed.

Split the three names into a doublet and a singleton as in the [class measurement](class_screen.md). Supply an aligned spin frame and a collective direction instrument on each side, beyond the class-only register. A side writes one direction and its frame setting. Only then do they exchange reports. The relative angle θ gives \(s=(1-\cos\theta)/2\). Keep every outcome, including equal and opposite directions. Spin orientation is an apparatus choice. Its correspondence to a bearing in space remains open.

On the paired spin factor of dimension \(d=2j+1\) each side uses the effect \(d|u\rangle\langle u|/12\) for each icosahedral vertex u, acting trivially on multiplicity. The vector is the symmetric power of \(d-1\) identical spinors. The twelve effects sum to the identity for d from 1 to 4 by exact angular averaging through degree three. The complement only needs these blocks on the stated preparations. See also [finite spin measurements](https://arxiv.org/abs/quant-ph/9803066).

The singlet gives joint probability \(d\,s^{d-1}/144\), including the uniform d=1 block. Each individual direction is uniform. For independent uniform relative rotation of the panels the density of s is \(d\,s^{d-1}\). With aligned panels there are four possible s values,
\[
 0,\quad(1-1/\sqrt5)/2,\quad(1+1/\sqrt5)/2,\quad1 .
\]
Multiply their frequencies \((1,5,5,1)/12\) for d=1 by \(d\,s^{d-1}\). The four rows are independent by polynomial interpolation. Thus **aligned reports predict the uniformly rotated means** without reporting d. Rotation on fresh copies tests the prediction. Using the aligned volumes directly changes the coefficient of area from .87533 to 1.95729. A bound ε on each of the four measured frequencies propagates to at most 2.01ε, .313ε and 6.365ε on the following three means. These are exact probability calculations with no claim of finite trial precision.

## The shortest implication

Adopt the proposed static de Sitter reference of radius R. Assign a cap the areal radius \(R\sqrt s\). Its area in units \(4\pi R^2\) is s and its proper volume in units \(4\pi^2R^3\) is
\[
 w(s)=(\arcsin\sqrt{s}-\sqrt{s(1-s)})/(2\pi).
\]
Call the uniformly rotated means a and w. Integrating against each angular density gives \(a_d=d/(d+1)\) and \(w_d=1/4-\binom{2d+2}{d+1}/(2\,4^{d+1})\). Integration by parts uses \(w'(s)=\sqrt{s/(1-s)}/(2\pi)\).

The third mean is \(Z=\mathbb E\ln d\), the entropy left unresolved by the class register. For the three [shared swap answers](common_area.md) the conditional weights of d are \((1,2,3,4)/10,(1,4,3,0)/8,(1,0,0,0)\). The tests verify these effects on all 42 determinant columns at each end. Consequently, with x=ln 2 and y=ln 3,
\[
 Z=\alpha a+\beta w+c,\quad
 \alpha=20(75y-113x)/93,\quad
 \beta=38656x/279-6656y/93,\quad
 c=974x/279-334y/93 .
\]
The Lean proof checks this identity, positivity of both slopes, and the maximum given the entropy ceiling. The [finite entropy decomposition](class_screen.md) gives \(S+Z=S(\rho)\), where S is logical entropy and ρ describes the triple's full readings. At the uniform reference \(S(\rho_0)=\ln27\). **At equal w** this gives
\[
  \Delta S+\alpha\Delta a=-D(\rho\Vert I/27)\le0,\qquad
  \alpha=.875331235878\ldots
\]
The maximum holds for finite variations and gives stationarity on differentiable two-sided variations. The two independent differences of the three sectors determine two coefficients. They supply no separate check on the physical area gain.

The [binary and ternary drives](two_units.md) change a by \((13/90,151/540)/6000\) and w by \((25/768,113/2304)/6000\). Use their signed combination \((113,-75)/188\) at either end. The opposite end stays fixed in its three means. The chosen end gives exactly zero volume change and \(\Delta a=-93/(20\cdot188\cdot6000)\). The logical entropy rises by **.00000307145 nats at GHI** or **.00000301042 at BFA** on the respective experiments. The area term is −.00000360841 nats. Direct diagonalization resolves the second-order deficits. Reversing the reported separation convention changes the sign of the inferred area gain.

## How far this goes toward gravity

The blank already has \(w=.10054977\) while \(w(a)=.08229373\). These means describe an ensemble of caps. A single sphere with a definite radius on this chart cannot have both readings. An entropy-neutral outward movement of each rim has positive area change per added volume. The two measured slopes would require the negative ratio \(-\beta/\alpha\) for that movement in the normalized units. A [public choice between a pair and a triple](angular_collar.md) preserves the maximum for uniform pairs. The [held pair test](cap_family.md) and [extra preparation](spin_control.md) bound the extension in other ways. [Two price bits](price_angles.md) independently predict the angular moments on the original singlets.

For [fixed-volume entanglement equilibrium](https://arxiv.org/abs/1505.04753) the volume is proper volume of the same physical region. A comparison of [matched boundaries](physical_balance.md) still has to establish that identification, the matter response and the independent gain. The calculation makes no choice of Newton's constant.

From the repository root run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.angular_caps`.
