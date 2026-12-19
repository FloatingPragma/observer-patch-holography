# What can observers read inside a regular ball?

**Three radial values together can remove an unknown pulse shape.**
The observer needs the integrals in two adjacent intervals. The
shape inside either interval can vary freely. There is also a test
of whether one direction can be missing that needs no choice of
the relative lengths of the intervals.

This is a finite implication inside the [regular flat
continuation](../CENTRED.md). That choice of field, the fixed
angular chart and the interpretation of a bin integral are inputs.
A separate experiment must distinguish that continuation from a
surface theory. Unison Spindle supplies the records and Loom the
control. The final law has not been found.

## 2a · What the two receivers compare

Keep one real angular component of degree $\ell$. Assign strictly
increasing clock labels to the ends of the received bins. Let
$I_i$ be the integral of the incoming function $j(v)$ on bin $i$.
The interpretation fixes the integral even as the duration varies.
A clock model that also rescales the readings needs its own test.

For clock labels $a<b$ define the proposed radial reading

$$
R_\ell(a,b) = \int_a^b P_\ell\left(\frac{2v-a-b}{b-a}\right) j(v)\,dv .
$$

Here $P_\ell$ is the Legendre polynomial. The reading is $r\phi$
at $r=(b-a)/2$ and $t=(a+b)/2$ in the chosen coordinates.
For the dipole write $D(a,b)=(b-a)R_1(a,b)$.
If $a<b<c$, then

$$
D(a,c)-D(a,b)-D(b,c)
   =(b-a) I_{bc}-(c-b)I_{ab}.
$$

Indeed $D$ is twice the first moment minus the sum of the endpoint
labels times the integral. The first moments cancel.
[Lean](RadialCancellation.lean) checks the cancellation, the
consequent ratio for a missing direction, the obstruction from
opposite signs and the nonnegative weighted sum.

## Which linear combinations are identifiable?

Fix $n$ bins and allow arbitrary integrable profiles with the recorded
integrals. Take all windows between bin boundaries. Count the
independent linear functions of the integrals obtainable as linear
combinations of the $R_\ell$. For $\ell\ge 1$ their number is
$\max(0,n-\ell)$.

**Upper bound.** The combined kernel must be constant almost
everywhere in each bin. Otherwise two equal-integral profiles
supported there can distinguish parts with different averages.
Each window integrates polynomials of degree below $\ell$ to
zero by Legendre orthogonality. This follows by integrating the
Rodrigues formula by parts $\ell$ times, since the first $\ell-1$
derivatives and the value of $(x^2-1)^\ell$ vanish at both ends.
Thus the constants must annihilate the bin integrals of these
polynomials. Their matrix has rank $\min(n,\ell)$. A nonzero
polynomial of degree below that rank cannot integrate to zero
on every bin, since it would need a root inside each one.

**Construction.** On $\ell+1$ consecutive bins put

$$
c_i = 1/\prod_{k\ne i}(t_i-t_k),\qquad 0\le i\le\ell+1.
$$

Weight each window $i<j$ by
$c_i c_j(t_j-t_i)^{\ell+1}$. On passing $t_i$, the difference
between the new kernel polynomial and the old one is

$$
c_i\sum_j c_j (t_j-t_i)
\left[(t_j-t_i)^\ell
P_\ell((2v-t_i-t_j)/(t_j-t_i))\right].
$$

The brackets are polynomial and symmetric in the endpoints by parity.
The term with $j=i$ vanishes after multiplication by the extra
difference. As a polynomial in $t_j$ the summand without the
weights has degree $\ell+1$ and leading coefficient
$P_\ell(-1)=(-1)^\ell$. Lagrange interpolation extracts this
coefficient by summing with weights $c_j$. Hence the jump is
the constant $(-1)^\ell c_i$. Starting at zero, the kernel
on bin $k$ equals $(-1)^\ell\sum_{i\le k}c_i$. Its first entry
is nonzero. Sliding the window gives $n-\ell$ independent rows
by their successive first entries. The [exact checks](test_axes.py)
use nonuniform rational labels and degrees one through seven.

No fixed nonzero row of bin coefficients works for every choice
of durations. It would have to annihilate the integrals of a
constant for every positive vector of bin widths. The sign
test below survives because it asks whether *some* row of
dipole comparisons must be nonzero.

## 2b · A test over every increasing clock

If the regular field is independent of one fixed spatial direction
in a ball centred on the observer, reflection in the perpendicular
plane leaves it unchanged. The dipole along that direction vanishes
on each centred sphere. Write $I_i$ now for the three dipole
integrals. By the cancellation above, for that unit direction $u$,

$$
u\cdot I_i=\lambda(t_{i+1}-t_i)
$$

with the same $\lambda$ on all adjacent intervals. Choose the sign
of $u$ so that $\lambda\ge0$. Every projected integral must then
be nonnegative. Rejecting that necessary condition excludes any
fixed missing direction in this continuation, even with arbitrary
interpolation and positive bin lengths. The converse need not hold.

Use the [registered test](AXES.md) and [reader](axes.py). The
dipole transfers $J$ and measured loop impulses give estimates
$Y_i$ of the integral as in the [electric comparison](../flat_inbox.py).
Condition on the transaction history. The detector model supplies
independent loop errors across bins. Bound their standard deviation
in any unit direction by $\sigma$ using the largest dipole frequency
and the row sum bound on its meter covariance.

For each grid centre $g$ normalize the nonnegative vector
$w_i=\max(0,-g\cdot J_i)$ to unit length. A zero vector scores
zero. Put $v=-\sum_i w_iY_i/\sigma$. Every unit direction in the
cell has dot product with $v$ at least

$$
g\cdot v - \sqrt{2}\,\|v\|/48.
$$

Before normalization, the two free coordinates on a cube face
are within $1/48$ of their cell centres. Normalizing vectors on
the same face cannot increase their distance since both norms
are at least one.

If a missing direction exists, fix its oriented representative
before the meter errors are sampled. In its cell the dot product
has nonpositive mean and Gaussian standard deviation at most one.
The minimum of the bounds over all cells is below that single
comparison. This explains why the upper tail needs correction
for the 96 spheres alone. A finite grid without the covering
allowance would leave untested axes between its centres.

An independent check on the rejected cases reconstructs transfers
from the opposite endpoints. It evaluates each cell's comparison
at all four vertices, using the operator norm of the actual meter
projection. A positive lower bound at the normalized vertices holds
on their whole cone. Add the inequalities with nonnegative weights
and apply the triangle inequality to the sum of the vertices.
This second calculation never promotes an unresolved cell.

The electric check chooses the weakest centre using the loop
instrument. Given that selection, the electric noise remains
independent. For a sequence of weights $w_1,\ldots,w_T$ use
$w_{i+1}-w_i$ on electric level $i$ with $w_{T+1}=0$. This
is the negative weighted sum of successive increments from zero.
Use variance $3/2$ for the paired levels and three for the last
close. Replacing the sum of the two electric readings by their
difference cancels the shared signal. The cancellation control
omits the last unpaired close.

## Can the transfers alone span the directions?

**Yes.** This retrospective control keeps the actual records,
directions, weights and scale. Compute the same lower statistic
after omitting the loop contribution. It is positive on all 96
starts. It exceeds the original numerical cutoff on 65, including
49 of the 50 resolved starts. The transfers in this calculation
have no loop noise. The cutoff here compares sizes only.
With just the negative loop impulse and the same transfer weights,
none clears the cutoff. The weights favour the transfer pattern.
This tests neither every loop reader nor a change of repair law.

The original result establishes the required directions of the
combined signal in the specified ball. The transfer control shows
why this evidence alone cannot identify propagating modes as
the cause. A reading at independently determined depth is missing.

## From all directions to a test of gravity

**The proposed beam comparison can use an arbitrary affine scale
on each ray.** It uses the same dipole measurements, with an
additional physical identification. The inequality below follows
from the [beam theorem](../FOCUSING.md) and the all-direction
bound. The surface experiment supplies neither null balance nor
the physical identification.

First convert the measured lower bound $z$ into a simultaneous
signal bound. Set $b=\sigma\max(0,z-z_*)$, where $z_*$ is the
one-sided limit for 96 starts. For the true mean impulses define

$$
m=\min_{\|u\|=1}\sum_i(-u\cdot I_i)_+ .
$$

Choose a minimizing direction before sampling the detector errors,
conditional on the history of the means and transfers. In its cell
the nonnegative weights are each at most one. The mean comparison
is at most $m/\sigma$, and the noise has standard deviation at most
one. The recorded minimum $z$ is no larger than this comparison.
Hence $m\ge b$ at the same simultaneous confidence level. This
inverts the direction test without choosing a favourable direction
from the readings.

Average over the unit directions $u$. The mean positive projection
of any vector is a quarter of its length. Thus
$\sum_i\|I_i\|\ge4b$. This statement about the calibrated impulses
requires no choice of clock intervals or ball geometry.

**Additional hypotheses for the optical reading.** Take a family
of twist-free pencils without caustics in the regime of
[the scalar focusing theorem](../FOCUSING.md). Use its real
conformal scalar, positive coupling $g$, $F=1-g\phi^2/6>0$,
null balance and optical evolution. On each ray use one affine
parameter throughout. Require $F'/F$ to agree at its two outer
cuts. No such condition is needed at the intermediate cuts.
Let $L(\omega)>0$ be the whole affine length on ray $\omega$.
For angular mean $\langle\cdot\rangle$ in the calibrated sky,
assume that each measured impulse maps to the dipole of the
scalar change along those rays with the same conversion $C$,

$$
\langle \sqrt{3}\,\omega\,\Delta_i\phi\rangle = C I_i .
$$

This source map needs an independent calibration. The calculation
permits other angular modes and arbitrary positive lengths of the
individual intervals along each ray.

Write $\theta$ for the logarithmic derivative of beam area in that
ray's affine parameter. The theorem gives
$-(\theta+F'/F)'\ge g(\phi')^2$. Integrate and use Cauchy–Schwarz
on each full ray to obtain

$$
L(\theta_{\rm in}-\theta_{\rm out})
\ \ge\ g L\int (\phi')^2 d\lambda
\ \ge\ g\left(\sum_i|\Delta_i\phi|\right)^2 .
$$

A positive affine rescaling cancels in the product on the left.
By the triangle inequality and then the angular mean square bound,

$$
4|C| b\le |C|\sum_i\|I_i\|
\le\sqrt{3}\left\langle\sum_i|\Delta_i\phi|\right\rangle,\qquad
\left\langle L(\theta_{\rm in}-\theta_{\rm out})\right\rangle
\ \ge\ \frac{16}{3}\,g C^2 b^2 .
$$

This is a consequence of the direction experiment, derived after
the comparison. On [L2-1473093](axes.json) the measured bound
is 7.87678 with limit 3.70869 and $\sigma=0.21685$. The predicted
minimum is about $4.357\,g C^2$. Each record's optical entry gives
the coefficient before $g C^2$. These numbers are conditional
predictions. No beam area, coupling or conversion was measured
by this experiment. A violation on the same calibrated family
would challenge the joint premises. Agreement alone could also
reflect shear or initial expansion.
