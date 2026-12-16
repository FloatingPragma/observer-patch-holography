# How many directions does the receiver resolve?

[Readers](README.md) · [Trial design](WINDOW_PLAN.md) ·
[Ordinary movement](walk.py) · [Integer checks](lattice.py) ·
[Bounded counter](window.py) · [Coherent control](ENERGY.md)

## Motion recorded on the links

Start with one lower at home 0, port 3. Other ports are
vacant. For each round give each cell 24 attempts with
fresh uniform internal edge choices and offer the gateway
once. The gateway is an ordinary fair exchange when
occupied at one end. Every failed attempt counts. The
sharp record sums over unoccupied choices. A specified
outgoing internal move has weight $1/60$, and staying
at the same port has weight $55/60$.

For a pitch $k$, multiply the five outgoing entries of
each row by $\exp(i k\cdot A_{ij})$, leaving the
diagonal unchanged. Call this matrix $T(k)$. For left
and right pitches $q,r$, one round is the block diagonal
of $T(q)^{24},T(r)^{24}$ followed by averaging the
two mouth columns. Starting at the left mouth, powers
give the joint characteristic function in each of the
24 destination classes. This predicts the readings on
fresh trajectories without fitting the steps. To compare
the total displacement use $r=R q$ with the far cell's
row vectors mapped by the [pulse turn](README.md) $R$.

| Offers | Fraction at home 16 | Mean squared sum in the aligned frame | Expected | Mean internal field work | Largest absolute error in a signed component |
|---:|---:|---:|---:|---:|---:|
| 1 | .10382 | 2.005 | 2 | .793 | .00247 |
| 4 | .18927 | 8.000 | 8 | 2.728 | .00478 |
| 16 | .36655 | 31.686 | 32 | 10.304 | .00541 |
| 64 | .49731 | 127.885 | 128 | 40.767 | .00360 |

The table uses 32,768 independent paths, reusing paths
across stops. The blank bridge adds half a work unit
exactly on the right. For each real or imaginary
component, including the masked destination terms,
the Hoeffding radius is .03416 rounded up at risk
$10^{-8}$ per comparison. The four stops use 888
such comparisons. The squared sums and work columns
are sample means outside that bound.

At port $i$ the five tangent directions sum to zero.
Their covariance contribution per attempt is
$(I-u_i u_i^t)/24$ by fivefold symmetry. Thus the
increments have zero conditional mean even across a
gateway offer. The trace per occupied attempt is
$1/12$, giving the fourth column. Within one isolated
cell the traceless quadratic part of the ray decays
by .9 per attempt by the [cell spectrum](../dipole/README.md).
At step $n$ the accumulated covariance is

$$
n I/36-(1-.9^n)(u_0u_0^t-I/3)/2.4 ,
$$

where $u_0$ here denotes the launch ray. The eigenvalue
1 of $T(0)$ is simple. Its first derivative on the
constant vector vanishes by zero divergence, so its
second derivative is the averaged one-step second
moment with a minus sign. Complex conjugation under
$k\mapsto-k$ and Hermiticity give an even leading branch
$1-|k|^2/72+O(|k|^4)$. Other eigenvalues stay separated
near zero. Raising $T(k/\sqrt n)$ to power $n$ gives
a limiting Gaussian characteristic function
$\exp(-|k|^2/72)$ on summing the ports. This is a
three-dimensional diffusive reading at shrinking pitch.

## Exact returns on one isolated cell

Use $\phi=(1+\sqrt5)/2$. The [edge table](axes.py) gives
integer triples $(r,s)$ with $2A=r+\phi s$. Its
conjugate is $2A'=r+(1-\phi)s$. For a net signed
current $n$ the receiver can form $X=n^tA$ and $Y=n^tA'$.
The six integer sums vanish exactly when $X=0$, since
$\phi$ is irrational. Replacing $\sqrt5$ by $-\sqrt5$
exchanges the slow and fast nonconstant triplets in
the port projector. The receiver can calculate $Y$
from the calibrated labels. An instrument measuring
$X$ at finite precision alone need not resolve $Y$.

Write $D$ for the thirty integer rows. The [certificate](lattice.py)
checks zero divergence and
$D^tD=\left(\begin{smallmatrix}24&-8\\-8&16\end{smallmatrix}\right)
\otimes I_3$. Thus $[A,A']^t[A,A']=10I_6$. The first
six oriented face sums form an integer matrix $B$
of determinant $-512$. Choose one path from port zero
to each port. Closing every edge with these paths
gives integer combinations of the six rows, checked
by multiplying by $512B^{-1}$. These closures generate
all loops by telescoping. The six faces themselves can
be reached and returned along a tail. This proves index
512. The twelve endpoint path sums occupy distinct
cosets, so an exact return also fixes the port.

For a sharp return use the same twisted matrix with
$D$ in place of $A$ and integrate its powered launch
diagonal against uniform measure on the six-torus.
Equality in the triangle inequality at spectral radius
one requires the phases to be a port gradient. Positive
holding weight forces eigenvalue one. This occurs at
the 512 characters trivial on the loop lattice.
Conjugating by the port phases identifies their local
expansions. Away from their neighbourhoods compactness
gives strict exponential decay. At each maximum the
launch projector has diagonal $1/12$, and the negative
Hessian is $C=D^tD/360$ by the same zero-divergence
argument. Rescaling each neighbourhood by $\sqrt n$
and bounding its integrand by a Gaussian gives

$$
P(X_n=0)\sim
\frac{512}{12(2\pi n)^3\sqrt{\det C}}
\simeq\frac{1401.94716}{n^3}.
$$

Here $\det C=405^{-3}$. Independent integer recursion
counts $55,3030,167200,9241420,511615500,28368979860$
returns at steps 1 through 6 with denominators $60^n$.
These counts include paths which returned before the
stop. The two exponents for exact and coarse readings
concern different resolutions. Neither gives a spatial
metric by itself.

## A counter with cubic growth

Keep $|Y|\le W$ by a veto at every increment. Record
refusals. The cut is a supplied operation. Both $W=13$
and $W=6.5$ admit the following construction.

Distinct visible points differ by at least $1/(8W)$.
In one nonzero coordinate the product of the difference
and its conjugate is $(r^2+rs-s^2)/4$, a nonzero
multiple of $1/4$. The conjugate difference is at
most $2W$. Packing gives an upper bound of order
$R^3$ inside visible radius $R$.

For any visible target $x$, express $(x,0)$ in the
six face rows in the two real triplets. This matrix
is invertible by the determinant check. Follow the
straight segment in coefficient space, rounding each
coordinate at the next half integer. Each crossing
books a triangle in the chosen orientation, with a
shortest tail from port 3 and its inverse. Each
completed word costs at most nine moves. The number
of words is $O(1+|x|)$ by the fixed inverse matrix.
The rounded endpoint is within $3\sqrt3/\phi$ of $x$
and its conjugate norm is at most $3\sqrt3\phi$ by
summing six half-face lengths. The nearest end of
each word is at most four moves away. This proves
admission at 13.

For 6.5 the [prefix check](window.py) fixes the crossing
error at $-1/2$ and takes the other five errors at
all 32 corners of their box. Convexity bounds the norm
at every intermediate point. It checks every prefix
of every positive word with doubled integers against
radius 13. Reversing the word exchanges the two endpoints
and gives the negative crossing. The peak bound is
6.41285. The check covers simultaneous ties in any
order. Separated target boxes therefore give a matching
cubic lower bound, even for graph balls in the origin
component. A reflected counter has the same lower
bound because all these paths avoid reflection. Its
two signs and twelve possible ports give only a
constant factor in the upper bound.

Of 127 targets on a grid and two long trips combined,
all are reached at either width with maximum miss
1.894 and peak conjugate norm 6.056 rounded up.
At width 3 the same routing reaches only the origin.
Other routings at width 3 are untested.

## Which records pay for this displacement?

With the ordinary electric field,
$\|n\|^2/2\ge(|X|^2+|Y|^2)/20$ by the orthogonal
columns above. A charge with bounded stored work
cannot explore the whole chart this way. In the
[separate return controller](../dipole/WORK.md)
each move is followed by its reversal, withdrawal
of the old path and loading of the chosen shortest
path. The pointer counts only the proposed move
that succeeded. Its record must survive independently
of the erased current. On the trip to $(-128,64,32)$
the 2,857 moves store 26,521.5 in the uncorrected
field. The corrected trip takes 12,905 extra moves,
draws 3,940.5 in positive electrical steps and
returns to zero net field price. The price of the
pointer and its controls is outside this calculation.
