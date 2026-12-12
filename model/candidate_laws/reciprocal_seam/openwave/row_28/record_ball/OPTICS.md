# How far does a two-colour comparison move the readings?

[Two turns](../horizon_response/normalization/pulse/turn/TWICE.md) would fix central clock ratios on the physical optical correspondence. [Two timed relays](../horizon_response/normalization/pulse/turn/README.md#the-clock-test-and-the-missing-scale) give equal counts where that interpretation requires a ratio near 81. The full relay cannot supply the light time.

The [three-colour instrument](recovery/reference/README.md) compares the two limiting weights with one unfiltered reference. The angular comparison also has a [port test](recovery/ports/README.md).

[Extending a report](recovery/README.md) gives the same optical radius from two extremal frequencies. One additional electric comparison tests whether a later signal can arrive.

The [electric delivery experiment](delivery/README.md) transmits the probe result to observer 0. It measures one free field comparison for either conditional length tested.

Use the same pair as the [hand comparison](test_joint.py). Observer 0
(a) takes local colour signs on matched preparations. Its lowest
enrolled neighbour (b) keeps the purifying partner and couples it to
a fresh probe j on b's other gateway. Compare the signs at a *conditioned
on the reported probe outcomes*. A balanced
probe moves the conditional readings by the same optical distance for
**either** outcome. It also predicts the likelihood of an entire
out-and-back sequence without knowing its turns.

The [comparison plan](DESIGN.md) uses the
[booked exchange](../../../electric.py#L57), pure two-colour probes,
calibrated sign analyzers and, for steering, selectable colour frames.
Both colours have the same electric charge. The exchange leaves no
distinguishing electric shift. Fresh copies and disclosure of the
probe outcomes are part of the protocol. [Flight.lean](Flight.lean)
checks scalar identities for the branch and path comparisons. These
commissioned measurements add no archived signal or flight time.

## The distance from the readings

The three signed means at a form a vector $x=r n$, with $0\le r<1$,
so a sign along $u$ has mean $x\cdot u$. Write
$$
 \rho=(I+x\cdot\sigma)/2,\qquad
 N=\sqrt{1-r^2},\qquad X=2\rho/N .
$$
Here $\sigma$ are the Pauli matrices. $X$ is positive with determinant
one. With $r=\cos s$ the [optimal sign metric](Ball.lean) is
$dr^2/(1-r^2)+r^2 d\Omega^2$. Dividing by the squared normalized
hand rate $N^2$ gives the optical metric in units of the unknown radius,
$$
 d\eta^2+\sinh^2\eta\,d\Omega^2,\qquad \eta=\operatorname{atanh}r.
$$
Indeed $X=\cosh\eta\,I+\sinh\eta\,n\cdot\sigma$. Its four real
coordinates lie on the unit future hyperboloid. Their Minkowski inner
product gives
$$
 \cosh d(X,Y)=\tfrac12\operatorname{tr}(X^{-1}Y)
             =\frac{1-x\cdot y}{N(x)N(y)}.
$$
Taking one point to the origin by determinant-one
congruence preserves this trace and the metric, and the radial distance
there is $\eta$. Thus distances can be computed entirely from sign
means. The pure surface $r=1$ is a limit at infinite optical distance.

## Two outcomes with an exact step

Represent the pure pair by its coefficient matrix $g$, row index a,
column index b. Then $\rho=gg^\dagger/\operatorname{tr}(gg^\dagger)$
and $X=gg^\dagger/|\det g|$. Every full-rank marginal admits this
description, with a two-colour purification. An arbitrary *mixed joint*
preparation with the same marginal need not give the same response.

Use $0<h<\pi$, $c=\cos(h/2)$, $t=\sin(h/2)$. Suppressing the
common phase, the exchange is $cI+i t S$ for swap $S$. Call the two
colours $0,1$ locally. Prepare the probe in $0$, then read it in
$(|0\rangle\pm |1\rangle)/\sqrt2$. On b the two outcome operators are
$$
 K_\pm=\frac1{\sqrt2}
 \begin{pmatrix} c+i t & \pm i t \\ 0 & c \end{pmatrix},
 \qquad K_\pm^\dagger K_\pm=\frac{I\pm t(t\sigma_x-c\sigma_y)}2 .
$$
They are complete, have determinant modulus $c/2$, and each effect
has eigenvalues $(1\pm t)/2$ as an unordered pair. Since b indexes
columns, $g'=gK_\pm^T$. For any invertible outcome operator $K$,
cyclicity gives
$$
 X'=\frac{g(K^\dagger K)^Tg^\dagger}{|\det g|\,|\det K|},
 \qquad \cosh d(X,X')=\frac{\operatorname{tr}(K^\dagger K)}{2|\det K|}.
$$
Thus both steps have length
$$
 q=\operatorname{arcosh}(1/c)=\operatorname{atanh} t .
$$
All outcomes count. Ignoring the outcome leaves the marginal at a
unchanged by completeness. The change appears when the records are
compared.

## Why the balanced probe is optimal

Fix the angle and a fresh pure two-colour probe. A simultaneous change
of basis commutes with swap, so take the probe to be $0$. Allow any
finite rank-one probe measurement with effects $w_j|v_j\rangle\langle v_j|$,
unit $v_j$, positive weights and sum $I$. Put $p_j=|v_{j0}|^2$.
The general outcome operator is
$$
 K_j=\sqrt{w_j}
 \begin{pmatrix}(c+i t)\bar v_{j0}& i t\bar v_{j1}\\0&c\bar v_{j0}\end{pmatrix}.
$$
Its determinant modulus is $w_j c p_j$, and its squared Frobenius
norm is $w_j(2c^2p_j+t^2)$. When $p_j>0$,
$$
 \cosh \xi_j=c+\frac{t^2}{2cp_j}.
$$
Completeness gives $\sum w_j=2$ and $\sum w_j p_j=1$.
At least one $p_j\ge 1/2$, hence one step is at most $q$.
All outcomes have positive probability at full rank. The largest
**guaranteed** distance is $q$, attained precisely when every
$p_j=1/2$. Only the balance condition is unique. Phases, the number
of effects and their weights can vary. The same bound holds with
continuous outcomes using the essential infimum and the corresponding
weighted integral.

An unbalanced measurement can send a selected outcome farther. At
$p_j=0$ it even produces a rank-one marginal. Reading the probe in its
preparation basis realizes this control alongside a shorter finite
branch. Thus $q$ bounds the worst-outcome optimum in this class.
It is no speed limit over arbitrary readouts.

## Steering, returns and an independent hand comparison

Factor $g/\sqrt{|\det g|}=X^{1/2}V$ with unitary $V$. In the
frame taking $X$ to the origin the next points are
$V(K_\pm^\dagger K_\pm)^T V^\dagger/(c/2)$. These are opposite
ends at distance $q$. A chosen unitary on b before the exchange
conjugates the effects, so every unoriented axis can be selected.
After each report update $g\mapsto g(K_\pm U)^T$ for that pre-rotation
$U$ and recompute $V$. This retains the unitary part of the previous
outcome. Rotating b alone never changes the starting readings at a.
The construction needs the calibrated initial purification frame or
equivalent comparisons that identify it.

* In $k$ balanced steps every endpoint lies within $kq$. A string
  of forward outcomes on one geodesic attains that distance. Reversing
  the tangent at the last point and choosing the backtracking outcomes
  retraces the path. The marginal returns, with a possible tracked
  change of the partner frame.
* In two steps the distance from the start ranges from zero to $2q$
  by continuously turning the second axis. For $k\ge2$ every point
  within $kq$ is reachable on some positive-probability branch.
  Induct by taking a predecessor one step away on a line through the
  start. Each setting chooses an axis before seeing its sign.
* The largest distance **guaranteed after $k$ steps** in the same
  finite probe class is $\operatorname{arcosh}(c^{-k})$. For any fixed
  start $Y$, completeness gives
  $\sum_j |\det K_j|\cosh d(X'_j,Y)\le\cosh d(X,Y)$,
  summing only invertible branches. Indeed $\sum_j g(K_j^\dagger K_j)^Tg^\dagger=gg^\dagger$.
  Take the trace against $Y^{-1}/(2|\det g|)$ and drop the
  nonnegative terms from singular outcomes. The determinant weights sum to $c$. Thus some full-rank
  branch raises the hyperbolic cosine by at most a factor $1/c$
  at each step. Balanced steps perpendicular to the direction back to
  $Y$ attain that factor for both outcomes by the hyperbolic right
  triangle identity. At the start any axis works.

The probability of a specified outcome is the ratio of squared
Frobenius norms of $g'$ and $g$. Since
$\operatorname{tr}(gg^\dagger)=2|\det g|/N(X)$, each binary step
has probability $(c/2)N(X)/N(X')$. Consequently
$$
 P(\text{specified path})=(c/2)^k\frac{N(X_0)}{N(X_k)},\qquad
 \frac{P(\text{path})}{P(\text{reverse})}
 =\left(\frac{N(X_0)}{N(X_k)}\right)^2.
$$
Use a fresh preparation at the endpoint for the reverse trial, with
its frame tracked. These probabilities count one specified sign string
under each policy. A sum over paths to the same point includes their
multiplicity. The likelihood ratio predicts the relative hand reading
without using either hand in the count. To test the hand on the same
pair, first restore its calibrated Schmidt frames. For a pure
two-colour pair its Schmidt coefficients are $\sqrt{(1\pm r)/2}$.
They match the exchange at $s=\arccos r$. Local basis changes,
including the relative phase, therefore put the pair in the hand's
reference preparation. The sign means alone do not fix that phase.

For $h=\pi/3$ from the centre, $q=\log(3)/2$. A first specified
sign has probability $1/2$ and gives $r=1/2$. Continuing straight
to $r=4/5$ has joint probability $5/16$. Backtracking to the
centre has joint probability $3/16$. Turning at right angles instead
gives $N=3/4$ and joint probability $1/4$ for either continuation.
These are predictions for separate policies.

## Scope of the scale

The distances above are dimensionless. If balanced steps were prompt
radial light comparisons with a central proper duration $T$ per step,
the radius would be $R=c_{\rm light}T/q$. The exact relation
$q/h\to1/2$ at weak exchange fixes a ratio to booked exposure. The
[material hand](../../../CLOCKS.md#which-clock-the-candidate-inherited)
calibrates such exposures. A physical inference still needs a reason
that these conditional transitions carry the light comparison of the
same observers, a clock for the elapsed duration including disclosure,
and a physical length conversion. No observer at a learns a remote
choice from its unconditioned sign statistics. The optical result alone
does not identify this ball with the Level 202 horizon or fix its
cosmological constant.
