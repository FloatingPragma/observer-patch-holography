# What if we grant a round reference?

**A round reference still permits both signs of the boundary response to the same GH source.** For every fixed orthonormal choice of directions and perpendicular offset below, at least one centre fails to give the positive curvature slope required by a common positive entropy increase. The conclusion concerns this class of comparisons. Different regions could have different entropy changes.

[Commands and signed comparisons](round_pilot.json) · [Calculation](round_pilot.py) · [Gauss and propagation checks](test_round_pilot.py) · [Nonround pilot](angular_cotton.md)

## 2a · A calibration using only three complex modes

Take the [three modes of CD](colour_modes.md) on ABC, normalized in the p=1/3 form. In the quiet, slow and fast directions the squared gains relative to the p=1/3 self means at d=p−1/3 are \(1,1-ad,1-bd\), with a=.145470, b=1.001263. Resolve both real quadratures. Cross measurements are the [signed means at 12](exchange_form.md) divided by the square root of the product of both self means.

Offset the quiet mode by t and use the complex weights \(n_0+i n_1,n_2+i n_3\) on the other two, for a real unit four-vector n. Normalize each transmitted arm. The overlap is the dot product after normalizing the five real numbers \((t,\sqrt{1-ad}\,n_0,\sqrt{1-ad}\,n_1,\sqrt{1-bd}\,n_2,\sqrt{1-bd}\,n_3)\). At d=0 these comparisons give exactly a round three-sphere of radius \(1/\sqrt{1+t^2}\). This intrinsic metric is supplied by the choice of launch family. The ambient angle between two launches can differ from their intrinsic distance.

For t=1 and the quiet offset, the antipodal cosine c from n and −n gives \(L=2c/[d(1+c)]\) with \(L=a(n_0^2+n_1^2)+b(n_2^2+n_3^2)\). Either nonzero d endpoint alone gives the same L. Direct propagation yields scalar slopes **+7.71916** on the slow circle and **−.83877** on the fast circle. The reference scalar is 12 on both. The uniform mean slope changes from +3.44020 to −5.57117 on exchanging the quiet and fast offset, even though the reference angles agree and the local GH action response is unchanged.

## 2b · A sharp bound over all such orientations

In the six real quadratures let \(\Lambda=\mathrm{diag}(0,0,a,a,b,b)\). Choose any orthonormal four-frame V and perpendicular unit e, and use \(Vn+te\) before applying \((I-d\Lambda)^{1/2}\) and normalizing. Define \(L=V^T\Lambda V,\ c=e^T\Lambda e,\ z=V^T\Lambda e,\ H=1+t^2\). The reference metric g is the unit three-sphere metric divided by H. Resolving the normalized derivative into tangent and normal parts gives
\[
 \dot g=\mathcal L_W g+\lambda g,\quad
 W=-(I-nn^T)(Ln+t z)/2,\quad
 H\lambda=t^2(c-n^TLn)+t(1-t^2)n^Tz .
\]
The tangent change is a relabelling. The reference scalar is constant, so its variation is \(-6H\lambda-2H\Delta_{\mathrm{unit}}\lambda\). Using
\(\Delta(n^Tz)=-3n^Tz\) and
\(\Delta(n^TLn)=2\mathrm{tr}L-8n^TLn\) yields
\[
 R'=t^2(4\mathrm{tr}L-6c-10n^TLn).
\]

The five-plane spanned by V and e intersects the two-dimensional fast space. On the span of e and the V component of a unit intersection vector, the positive compression of Λ therefore has trace at least b. This gives \(\lambda_{\max}(L)+c\ge b\), also when e itself is fast. And \(\mathrm{tr}L+c\le2(a+b)\). Consequently
\[
 \min_n R'\ \le\ t^2(8a-2b)<0\quad(t\ne0).
\]
The sign follows from \(6488x^2-7440x+945\) evaluated at one fifth of the root sum. The original quiet offset attains equality. At t=0 all responses are reparametrizations of an equator and R′ vanishes.

Even the nonzero first variations are relabellings and local rescalings of the round reference. An independent proper ruler must fix those freedoms. A common source setting on different launches establishes no requirement of homogeneous material stress across their inferred centres. This check excludes reading uniform area loss directly from this family alone.
