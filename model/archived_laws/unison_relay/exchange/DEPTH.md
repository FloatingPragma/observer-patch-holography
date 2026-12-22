# How much geometry can receiver 14 recover?

**An angular chart is recoverable. Physical depth remains ambiguous.**
Two short response measurements across a controlled set of sources
recover the ring operator. Its first nonconstant eigenspace has
rank three. It gives the correct angular separations and unseen
waveforms. The same signals have a three-coordinate description
with nearest-neighbor coupling. Neither rank is a count of spatial
dimensions inhabited by an observer.

[Settlements](README.md) · [Angular fit](chart.py) · [Results](chart.json)
· [Additional return](depth.py) · [Bounds](depth.json) · [Lean](Depth.lean)

## 1 · Which inputs does the inversion use?

On each full L0 settlement, receiver 14 gets the agreed history after
consent. Identify one copy of each ring report by its channel label
and origin write. The period is the registered $\pi/(6\ln3)$ at each
home. The [bearing experiment](BEARING_PLAN.md) includes a sweep over
24 possible first currents in both orientations. The probes are held
through 25. All later currents vanish during the hold. The 48 runs
use common meter errors, so differences reveal a signal far more
precisely than a noisy history could. This is a calibration across
controlled preparations.

For each opposite pair let $d_k$ be the positive minus negative
imaginary triplet trace at write $k$. The traces have means
$3\sin(v_k/3)$ for one orientation and the opposite for the other.
On the small-angle branch $v_k=3\arcsin(d_k/6)$. The fit assumes
odd response, this branch, a unit impulse in the specified apparatus
and the calibrated [Loom action](../../unison_loom/ACTION.md).
It uses no table of coordinates, source locations or link matrices.

## 2a · Recover the angular chart before looking at the coordinates

With column vectors put $g(v)=\tfrac{12}{25}(\sin(v/3)+\sin(v/2))$.
For a zero initial angle $v_1$ the hypothesized dynamics gives

$$
 Lg(v_2)=3(2v_2-v_3),\qquad
 v_{k+1}=2v_k-v_{k-1}-L g(v_k)/3.
$$

Choose a basis of 11 forces from the measured second reports.
The corresponding third reports determine $L$ on their span.
Set the remaining mode to zero by the minimum-norm inverse.
This extension assumes a conserved direction. A change acting only
on the unexcited mode would go undetected. The other 13 third
reports are withheld. So are every later report and every doublet.
The calibration indices and the complete fitted matrix are
[archived](chart.json). This is a retrospective comparison.

The fitted matrix is symmetric to numerical precision. Its spectrum,
including multiplicity, agrees with

$$
 0,\quad (5-\sqrt5)^{[3]},\quad 6^{[5]},\quad(5+\sqrt5)^{[3]}.
$$

Orient the 12 channels by the signs of the null vector. In the
first positive eigenspace, collect the three eigenvector components
at each channel and normalize the row. The row dot products are
independent of basis. Only at this point compare them with the
[reference round chart](../../unison/round_screen/geometry.py).

| Paired comparison | Largest absolute residual |
|---|---:|
| Operator against the signed incidence product | $2.40\times10^{-14}$ |
| Angular dot products | $7.17\times10^{-15}$ |
| Held third half-differences | $1.50\times10^{-15}$ |
| All later half-differences through 25 | $1.20\times10^{-14}$ |

**A separate single-history route.** Enumerate the shortest
five-cycles of the reciprocal partners reported on the first write.
Start each cycle at its smallest label towards its smaller cycle
neighbor. Build signed cycle incidence $C$ on the observed contacts.
Use the support of the copied reports to align the cycles with meter
labels. All 304 deliveries checked at 14 give the same $C^\top C$.
This route uses the architecture through the actual appointments and
assumes a uniform response. It is independent of the paired amplitudes.
It recovers no absolute radius. The equality of the two operators
tests the uniform response assumption on the excited subspace.

**Noisy histories.** In the other 256 runs, supply neither impulse
label nor location to the predictor. Use both imaginary channels on
all 12 rings at writes 2–13. Start with a uniform mixture over both
orientations of all 30 contacts inferred from nonzero off-diagonals
of the recovered operator. This even includes the six withheld
source locations excluded from the preparation. Update its weights
from those reports with the calibrated Gaussian variance three.
Predict writes 14–25. Summed log likelihood gains are 24.74 against
zero, **18.99 against leaving the mixture unchanged**, and 30.63
against cyclically permuting the response operator by one label and
using the same inference. The single-history contact route gives
the same 18.99. This test uses fresh errors relative to the sweep.
The choice of analysis came after the bearing experiment.

## A minimal path for this response

[Three-coordinate reader](chain.py) · [Numbers](chain.json)

Take the original impulse at edge 0 of the [remote panel](REMOTE_PLAN.md).
Let $B$ have rows $e_1$ at 0,1, $-e_3$ at 2,3,
$+e_2,-e_2,-e_2,+e_2$ at 8 through 11, and zero elsewhere.
Here $e_j$ denotes a unit row in three coordinates. Direct integer
multiplication on the delivered incidence gives

$$
 C^\top C B=BM,\qquad
 M=\begin{pmatrix}6&-2&0\\-1&4&-1\\0&-2&6\end{pmatrix},
 \qquad B^\top B=\operatorname{diag}(2,4,2).
$$

The last matrix symmetrizes $M$. Each row of $B$ is zero or a signed
coordinate, so $g(Bx)=B g(x)$ exactly. The recurrence with $M$ and
$x_1=0$, $x_2=(s/3,0,0)^\top$ reproduces $v_k=Bx_k$ throughout
the hold. At 14 the three ring angles are $(-x_3,x_2,-x_2)$ where
subscripts here denote components. Its electric means start at zero
and change by minus the outward rows of $CB$ applied to $g(x)$.
The resulting local waveform differs from the full surface prediction
by at most $5.0\times10^{-16}$. For every other single edge $j$
the [reader](bearing.py) constructs the columns in turn from
$u=C_{j,:}^\top$, $b=6u-Lu$, $a=(4b-Lb-2u)/2$, and checks the same
identities with $B=[u,b,a]$.

The moments $e_3 M^j e_1^\top$ for $0\le j\le4$ are
$0,0,2,32,352$. The three-by-three Hankel determinant is $-8$.
For an exact realization of these moments by a fixed matrix
and two linear ports, the Hankel matrix factors through the
coordinate space, so at least three coordinates are necessary.
This is a lower bound for the linearized recurrence in that class.
It gives no lower bound on physical dimension or arbitrary nonlinear
memory.

Linearization gives $g(x)\simeq 0.4x$ and squared angular frequencies
$4\arcsin^2\!\sqrt{\lambda/30}$ per active write. The first two
fit $\omega_\ell^2=\mu^2+c^2\ell(\ell+1)$ for $\ell=1,2$ with
$\mu^2=0.14071$, $c^2=0.11986$ in unit-radius coordinates.
The naive $\ell=3$ extrapolation gives 1.57904 versus 1.05423.
The exact waveform beats the particular projection that keeps only
the two lowest linear modes by 44.82 log units on the 128 signed runs.
It beats the three-mode linear response by just 0.166. Both controls
retain the nonlinear meter. A two-band correspondence has a limited
domain. See [Loom's continuum comparison](../../unison_loom/RELATIVITY.md).

## 2b · Would a quiet interior necessarily leave a return?

Take $y=v_2$, $z=v_3$, $w=v_4$ from the paired traces.
The fourth-write residual is

$$
 R=w-2z+y+L g(z)/3.
$$

Test a specified class of proposed extensions. The auxiliary
coordinates start quiet. A force $x=g(y)$ gives a displacement
$h=-T^\top x$ on 3 and the only extra term on 4 is $R=-T\psi(h)$.
The return is reciprocal. Assume $h\cdot\psi(h)\ge m\|h\|^2$
with $m>0$ at the reached values. These assumptions imply

$$
 m\|T^\top x\|^2\le x\cdot R\le\|x\|\|R\|.
$$

[Lean checks the implication](Depth.lean), including linear combinations
and the exact-zero case. An exactly closed surface recurrence would
force a common linear $T^\top$ to vanish on the 11-dimensional tested
span. The measured largest residual norm is $2.50\times10^{-15}$
up to rounding. This scale describes floating-point agreement with
paired errors cancelled. It is no physical confidence limit.
The measured $g(z)$ lies in the tested span to $1.7\times10^{-16}$.

**Sensitivity control.** In the comparison formula put $T=P/4$
with $P$ projecting onto the responding span and $\psi(h)=h$.
The predicted additional norm is at least 0.01174. Under independent
meter errors a single known-source fourth trace would give only
$4.57\times10^{-5}$ expected log units on average for that change.
This is a calculation of sensitivity, with no artificial detector
runs. The strong check uses the paired preparation.

A delayed return, initial interior correlations, a different
instrument or a bulk encoding of the same observable degrees of
freedom can evade this test. Physical depth needs a new comparison.
[The gravity design](DIAMONDS.md) separates the available directions
from this missing calibration.
