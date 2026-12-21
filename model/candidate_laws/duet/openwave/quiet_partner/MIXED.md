# Two directions at one partner

Duet L0 · 1 and 2a · OW-06, 08 and 29

**Giving 15 two neighbours it can turn with changes the
cancellation reading at 6 by more than a sum of independent
effects predicts.** A three-component internal polarization
accounts for the difference. This comparison uses calibrated
internal axes. Spatial bearings require their own comparison.

[One-contact test](README.md) · [Two early readings and a rival axis](EARLY.md) ·
[Calculation](mixed.py) · [Probabilities](mixed.json) ·
[Independent draw](mixed_draw.py) · [Counts](mixed_draw.json)

## A second opening and a reserved detector setting

Use the [same conditional launch](README.md) with an additional
opposite placed at 5 or 13. Cross that choice with 10 or 12.
This new opening has six signed homes. Both signs have the same
exit law in all four preparations. The quiet contacts that can
turn 15 are 5–15 and 10–15. Other turns at 1–5 or 12–13
preserve the price and upper readiness. The [support check](settle_cross.py)
and [receipt](settle_cross.json) cover all eight panels through
settlement and delivery. Each has 218 to 222 transient integer
records, each with a possible immediate cancellation, and four
remaining opposite signs after settlement.

At a strict departure on question 9 at 6, read the probability of
tag 4 for setting 1. The reconstruction below uses setting 0 for
the joint contact preparation and reserves its entire setting 1
response. It uses **both** settings on the 5-only arm. The direct
calculation includes all histories at the specified age. The
two settings are fair at strict exit and selected by the lottery.
The readings are local. Contacts on faces 4 and 5 could disclose
one placement directly. We do not remove these contacts in this test.

| Homes with opposite signs added to 1, 4 and 15 | Calculated | Tag 4 in 65,536 conditional draws | Fraction |
|---|---:|---:|---:|
| 13 and 12 | .981485 | 64,356 | .981995 |
| 5 and 12 | .909088 | 59,537 | .908463 |
| 13 and 10 | .895877 | 58,660 | .895081 |
| 5 and 10 | .837059 | 54,955 | .838547 |

Subtract both single-contact fractions from the joint fraction and
add back the baseline. The prediction is +.013579. The draw gives
+.016998 with standard error .002244, adding the four independent
binomial variance estimates. This is 1.52 standard errors above
the prediction and 7.57 above zero. The other setting gives a
calculated +.010105. An additive account of the tag probabilities
fails. Nonlinear local memory is one explanation.

The draws use positive launches and condition directly on the
specified age, strict departure and setting. Given these conditions,
the numbers of intervening quiet turns in the ten gaps have
independent geometric laws. Within each gap the two eligible
contacts compete in order. Their ordered products matter. The
sampler draws the local work label before the phase tag and checks
48 histories against the native instrument. These draws test the
terminal probabilities. They cannot resolve the rare input
probabilities used in the following exact inversion.

## What the single contacts determine

Write the contrast as $y_t(n)=2P_6(4\mid t,n,\text{strict})-1$.
Use the three real coordinates of a traceless two-level polarization
with initial pole $z$. A fair turn about unit axis $a$ averages
the polarization by $cI+(1-c)aa^T$. In the frame used by
[the control](precision.py) the 5 and 10 axes are
$a=(0,p,-q)$ and $b=(p,q,0)$, respectively, with
$p^2=(1+1/\sqrt5)/2$, $q^2=1-p^2$, $p,q>0$.
The two unit read directions are

$$
D_t=((1-c)/\sqrt5,(2t-1)q\sin(\pi/6),C).
$$

Here $c=\cos(\pi/6)$ and $C=c+(1-c)p^2$.
These axes follow from the [ports](../TURN_WORDS.md) up to
coordinate conventions. The verifier compares this formula to the
native upper matrices. The reconstruction assumes that $a$ lies
in the $yz$ plane, $b$ lies in the $xy$ plane, and the two reads
reflect in $y$. It assumes equal turn rates. It infers their
overlap without using its numerical value.

Put $P=aa^T$, $Q=bb^T$. The generator in the joint preparation
is $G=2I-P-Q$. In a single-contact preparation keep only $I-P$
or $I-Q$. Summing the geometric gaps as in the [first test](README.md)
gives

$$
y_t(n)=D_t^T F_n(G)z,\qquad
F_n(\lambda)=\frac{(1+g\lambda)^{-n}}{1+h\lambda}.
$$

Here $g=L/T$ and $h=L/A$ for one contact. The baseline gives $C$.
The 10-only contrasts $B_1,B_2$ at ages 1 and 2 give
$g=B_1/B_2-1$ and $h=CB_2/B_1^2-1$ since $Qz=0$.
For the 5-only age-one contrasts $A_t$ recover

$$
P_t=D_t^T Pz=\frac{A_t-B_1}{1-B_1/C},\qquad
a_z^2=\frac{P_0+P_1}{2C}.
$$

## Three decay rates and the second setting

The eigenvalues of $G$ are $1-\delta,1+\delta,2$ with
$\delta=|a^Tb|$. The eigenvectors are the normalized sum,
difference and cross product of the axes, up to order and sign.
Their absolute projections on $z$ are
$(\sqrt5-1)/4,1/2,(\sqrt5+1)/4$ in increasing order.
Both read directions are closer to $z$ than the smallest
projection, since $\|D_t-z\|=\sqrt{2(1-C)}<.273$.
Thus every spectral weight $(D_t^Tv)(v^Tz)$ is positive.

For a direct rank check take six **calculated** joint setting-0
contrasts $u_j$ at $n=1+12j$ for $j=0,\dots,5$. Form
$H_{ij}=u_{i+j}$ and $H'_{ij}=u_{i+j+1}$ for $0\le i,j\le2$.
The three different nodes $(1+g\lambda)^{-12}$ give an invertible
Vandermonde matrix. The middle diagonal factor in $H$ is positive,
so its rank is exactly three. The smallest singular value is about
$.0000113$. The generalized eigenvalues of $(H',H)$ give the
nodes. Their twelfth roots are .988997, .971697 and .961304.
The corresponding rates recover $\delta^2=.200000$.

Solve the three initial equations for setting-0 weights.
To predict setting 1, write $\Delta P=P_1-P_0$,
$y=b_y^2=\delta^2/(1-a_z^2)$. The moments of the weight
difference at powers 0, 1 and 2 of $G$ are

$$
(0,-\Delta P,(y-3)\Delta P).
$$

Indeed $Gz=2z-Pz$, $G^2z=4z-3Pz+QPz$ and the change of read
direction is entirely in $y$. These three moments determine the
three weight differences. The resulting setting-1 predictions at
ages 1, 9 and 61 are .950504, .837059 and .554746. Direct native
averaging agrees to $10^{-8}$ on all seven checked ages.
[An alternative calculation](EARLY.md) needs only ages 1 and 2
at the first joint setting with the single-contact calibrations.

## Why a distribution of single decay rates can fail

Consider any static mixture
$y_t(n)=E[c_t\rho^{n-1}]$, $|c_t|,|\rho|\le1$.
The coefficients and rates may be correlated. The latent
distribution must be the same at all ages and for both settings.
Let $d(n)=y_0(n)-y_1(n)$. For $x=\rho^{20}$ the polynomial
$f(x)=1-x(4x-3)^2$ lies in $[0,1]$, since
$f(x)=(1-x)(4x-1)^2$. Hence

$$
y_0(1)-9d(21)+24d(41)-16d(61)
=E[f(x)c_0+(1-f(x))c_1]\le1 .
$$

The [calculated contrasts](precision.json) give **1.00623308**.
An absolute error below .000062 on each contrast would retain the
violation. The samples here do not attain that precision. This
excludes that common scalar mixture on the calculated domain.
An age-dependent selection law or a classical vector carried at
15 can evade this bound. The three rates alone establish neither
quantum nonclassicality nor a three-dimensional space.
