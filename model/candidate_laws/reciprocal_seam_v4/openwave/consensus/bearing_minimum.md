# How many light bearings does the shear test need?

**Eight fixed directions recover the smeared curl for arbitrary perturbations.
Four suitably steered directions suffice on a ring.** The
[construction and calibration](cone_shear.md) assume local readings of
$H_{kk}=H_{\mu\nu}k^\mu k^\nu$ for future null vectors $k=(1,n)$,
$|n|=1$. A bearing here is directed. Two simultaneous opposite bearings
count twice. The bounds concern available local settings, even if each trial
samples only one. They do not count shots or equate a long echo with a
local reading.

## Three smooth bearings cannot give a compact invariant

Use an open chart in a time slab with coordinates $(m,x,y,z)$ and metric
$A^{-2}(\eta+H)$, with $A=1$ or $A=m>0$. The score is linear to
first order, with background settings independent of the perturbation,

$$
 I(H)=\int T^{\mu\nu}H_{\mu\nu}\,d^4x,\qquad
 T=\sum_{i=1}^d c_i k_i\otimes k_i .
$$

Absorb all density factors into the weights. Require $C^1$ coefficients
of compact support inside the chart and $C^1$ directions distinct on
a neighbourhood of their combined support. Require zero score on every
compact infinitesimal coordinate change. This is necessary to extract a
linearized Einstein response on a background with $G+\Lambda g=0$
using just these readings, with no independent coordinate anchors.

The conformal part of a coordinate change drops out since each vector
is null. Integrating the remaining symmetric gradient by parts gives
$\partial_\mu T^{\mu\nu}=0$. Any three distinct directions on the
unit sphere are affinely independent because a line intersects it at
most twice. For $d\le3$ the columns $k_i$ thus admit a bounded left
inverse on a compact neighbourhood of the support. Expand the divergence
and apply that inverse. With $D_i=\partial_m+n_i\cdot\nabla$, this gives

$$
 D_i c_i=\sum_j B_{ij}c_j
$$

for bounded coefficients, since only first derivatives of the directions
enter. The weights vanish before their support. Along each characteristic
integrate from that past slice, or from the last entry into the
neighbourhood where all weights are zero. The spatial supremum of their
absolute values is bounded by a constant times its time integral from
the past slice, hence is zero. This argument leaves open singular tests,
merging directions, nonlocal boundary data and additional instruments.

**Sharpness for a general invariant.** Take $\alpha=3/5,\ \beta=4/5$,
$v=(1,0),\ w=(3/5,4/5)$. Use the four fixed vectors
$(1,\pm\alpha v,\beta),(1,\pm\alpha w,\beta)$ and
$l=(1,1,-1,-1)$. For a smooth compact window $\psi$ choose
$c_i=l_i\prod_{j\ne i}D_j\psi$. The divergence is zero since
$\sum l_i k_i=0$. On the flat control
$(H_{xz},H_{yz})=(y,-x)(x^2+y^2)/8$, with just these symmetric entries,
the score is $-4\alpha^4\beta w_x w_y\int\psi=-(15552/78125)\int\psi$.
Indeed the three differentiated factors
after integration by parts use
$\partial_v\partial_w^2[(v_x y-v_y x)(x^2+y^2)]=4w_x w_y$
for the first pair, and the negative for the second. This is a different
invariant. For example it vanishes on the de Sitter control in
[the replay](cone_shear.py). There the transverse factor is linear.
Two transverse derivatives kill it. A single one gives zero after
summing the other three directions, and the pure time derivative
cancels between opposite transverse bearings.

## Why the ring still needs four

The ring weights in the [curl experiment](cone_shear.md) multiply
$aH_{m\phi}+bH_{z\phi}+cH_{r\phi}$ in the unit cylindrical frame.
There $s=\sqrt{b^2+c^2}$ selects the second axis
$(b e_z+c e_r)/s$. At zero choose either meridional axis. All four
bearings remain distinct, but the axis need not extend continuously
through those zeros. A separate lower bound works even with measurable
steering for this score.

For a nonzero smooth compact axisymmetric window $\psi(m,r,z)$
away from $r=0$, put $f=A^2\partial_r\partial_z\psi/r$. Then
$(a,c)=r(\partial_m f,-\partial_r f)/(2A^2)$. Compact support forces
$f$ to be nonzero somewhere. At a fixed such z choose the sign of f
to make it positive somewhere. On a rectangle in m,r with the support
strictly inside, maximize this signed f plus $\epsilon r$ for small
positive $\epsilon$. At the interior maximum $|c|>|a|$, hence also
on an open set. The same reasoning works for the cubed polynomial window
of the replay, which has the required continuous mixed derivatives.

Here the score tensor has rank two with spacelike image spanned by
$e_\phi$ and $a e_m+b e_z+c e_r$. It cannot be a sum of at most
three null squares. After combining repeated directions and deleting
zero weights, independent columns force the image of the sum to be
their span, which contains a null vector. Equality on arbitrary smooth
H requires equality of the weights almost everywhere. Four therefore
attain the minimum for this window with measurable steering.

## Why fixed directions need eight for this curl

Let $W$ be any constant symmetric tensor invisible to every selected
fixed bearing. The same holds for $H=uW$ for every smooth compact u.
For a nonzero smooth compact smear of the curl, all six entries

$$
 W_{mx}, W_{my}, W_{xz}, W_{yz}, W_{xy}, W_{yy}-W_{xx}
$$

must then vanish if the readings determine that smear. Here is why
integration cannot hide one of the six. Move the derivatives in the
[curl formula](cone_shear.md) onto the window, including any known
normalization, and Fourier transform in space. The resulting homogeneous
equation for the window at frequency $\xi$ has the following successive
leading coefficients, up to nonzero constants.

* Order two in m gives $\xi_x W_{yz}-\xi_y W_{xz}$.
* When that polynomial vanishes identically, order one gives
  $\xi_z(\xi_x W_{my}-\xi_y W_{mx})$.
* When both vanish, order zero gives
  $\xi_z[(\xi_x^2-\xi_y^2)W_{xy}+\xi_x\xi_y(W_{yy}-W_{xx})]$.

Any nonzero leading polynomial gives uniqueness from zero past data
on a dense open set of frequencies. Continuity then forces a zero
window. The argument includes compact $C^2$ windows, since at most
two time derivatives act after the spatial transform. Thus the six
independent coordinate functionals belong to the
span of the bearing readings. Restricted to tensors with those six
entries zero, the readings still contain the columns $1,2n_z$ from
$H_{mm},H_{mz}$. These are independent because constant $n_z$
would confound $H_{mx}$ with $H_{xz}$. The rank is at least eight.
The two rotated crosses [realize eight](cone_shear.py). A smaller set
requires additional restrictions or a change of measurement.
