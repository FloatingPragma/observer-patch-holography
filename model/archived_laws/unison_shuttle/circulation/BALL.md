# Can the same current drive waves in a filled ball?

**Eight of sixteen ordinary histories rule out every constant
step of one vacuum model.** This includes each of the five
histories in which receiver 0 [distinguishes contributions
from both signs](SOURCES.md). The electric readings and the
signed transfers suffice. Moving the stations inward, changing
the initial field or adding a static reference cannot repair
that prediction on those histories.

[Plan](BALL_PLAN.md) · [Geometry](ball.py) · [Rational bounds](certificate.py)
· [Induction](induction.json) · [Combined prediction](wave.json)
· [Independent wave test](test_wave.py)

## 1 · A spatial interpretation with a prediction to lose

Use receiver 0's survey from each full settlement separately.
Cone each of the 80 triangular homes to a common point. The
42 corner directions have unit length. Translate the coordinates
to put the receiving station at the origin of its chart. No
instrument measures the apex or the depth of this filling.
For the crossing comparison put stations at the centroids of
the **outer triangles**. This differs from the normalized
directions of the [dilution example](VOLUME.md).

Each internal triangular face separates two homes. Orient
it from lower to higher home number. A charge moving into
the lower home contributes positive $f$ in that convention
for inward current. Let $D$ take the outward sum on each
tetrahedron. Orient each radial edge out from the apex. The
signed edge sum around an internal face gives a matrix $C$
with 120 rows and 42 columns. Exterior degrees of freedom
are set to zero. Thus $DC=0$, $C\mathbf1=0$, and $C$ has
rank 41. Stored ring orientation differs by signs $s_v$
verified from the delivered chart.

Assign the electric readings plus any common static reference
to displacement fluxes $X_t$. To encode opening charges with
zero exterior flux choose a reference with divergence equal to
the initial charges. Neutrality ensures existence. Let $h_{tv}$
be the radial magnetic intensity integrated along a spoke and
over a write. Use the noiseless loop signal $z$ in the assignment
$h_{tv}=-2s_v z_{tv}/m_v$ where $m_v$ is ring length. Then
the [observed balance](SOURCES.md) has the integral Ampère form

$$
X_t-X_{t-1}=f_t+C h_t .
$$

Taking $D$ gives the recorded change in charge. A common spoke
value on a given write is invisible. This matches a finite
comparison of face fluxes. It uses the same identity as the
surface interpretation and supplies no independent evidence
for the extra dimension.

## 2a · What does the vacuum hypothesis add?

Use barycentric coordinates $\lambda_i$ in a tetrahedron of
volume $V$ with apex indexed by 0. For a spoke take the Whitney
field $\lambda_0\nabla\lambda_i-\lambda_i\nabla\lambda_0$.
For the side opposite vertex $v_i$ take the outward unit-flux
Raviart–Thomas field $(x-v_i)/(3V)$, with the global orientation
sign. The [geometry check](test_ball.py) verifies unit degrees
of freedom, curl, reflection and the inner products $M_1,M_2$
by separate quadrature. The spoke fields have vanishing tangential
trace on the exterior. The flux fields have vanishing normal trace
there. This is a particular boundary condition.

Suppose each origin interval corresponds to one common positive
conformal step $d$ in units of the ball radius with light speed
one. Use an explicit staggered vacuum update with the same
electric fluxes and radial field. The weak Faraday comparison is

$$
h_{t+1}-h_t+g M_1^{-1}C^\top M_2 X_t=0,
\qquad g=d^2 .
$$

One power of $d$ is in the integrated intensity and the other
is the induction interval. A spatially constant conversion ratio
can instead be absorbed in $g$ for the residual tests. The
speed comparison needs the stated light calibration. General
boundaries, substeps, variable lapse and nonlinear media lie
outside the test.

### The magnetic meter alone leaves room

[Reader](induction.py) · [Independent calculation and controls](test_induction.py)

For $T$ writes take all $T-1$ interior cuts, using the next
opening means and the imaginary reports. Subtract the time
mean to allow arbitrary static electric offsets. Project off
the common spoke to allow any invisible intensity. In spoke
coordinates whiten the induced loop noise, whose original
variance is $(39/25)(2/m_v)^2$. Diagonalize the differenced
time covariance on the centred subspace and the transformed
electric covariance in space. The resulting score has form

$$
Q(g)=\sum_i\frac{(a_i+g b_i)^2}{r_i+g^2 s_i}
$$

with $41(T-2)$ degrees of freedom under the specified gain
and independent Gaussian calibration. All nonterminal closes
belong to the conditioning set. For each gain use upper
tail 0.01/17. Inverting these tests covers a true fixed gain
without fitting a parameter to the residual. In a gain interval
each term has its minimum at an endpoint or a zero of its
numerator. Bisect in $g/(1+g)$ and discard intervals where the
sum of these lower bounds exceeds the threshold. The [output](induction.json)
reports an outer interval, not acceptance of every interior point.

On full L1-910326 the retained interval lies inside
$[0.00874,0.01437]$. On fifteen fresh histories the upper
end is below 0.063. L1-990040 leaves arbitrarily large gains
in play. The gain 0.01 survives each individual test with
the stated allowance. The score is close to the limit on
L1-910326. A separate external check on the sixteen independent
fresh starts gives a summed score greater than 31,957 on 30,750
degrees of freedom even allowing a different gain on each.
Its upper tail is below $7.65\times10^{-7}$. This external
comparison is unavailable to any single observer.

### The combined wave test is stronger

[Follow-up plan](WAVE_PLAN.md) · [Reader](wave.py) · [All gains](wave.json)

The two comparisons share noise. Eliminate $h$ by differencing
the Ampère equation and applying induction to the **same** fluxes.
For $A=C M_1^{-1} C^\top M_2$ this requires

$$
X_{t+1} - 2X_t + X_{t-1} + g A X_t = f_{t+1}-f_t .
$$

Use cuts 1 through consent, centred on $t=2,\ldots,T-1$.
No measured magnetic report enters. Test the forecast from
the actual source, allowing arbitrary initial data. For each
of 21 reference values $r=0,0.005,\ldots,0.1$ build weights from
the transfers and the geometry alone. In each of the 41 positive
left modes of $A$ at eigenvalue $\rho$ take $L$ with stencil
$[1,r\rho-2,1]$. Project the source difference onto the unit
left mode, giving $v$. Solve $LL^\top w=v-c\mathbf1$ with
$c$ chosen so $\sum w=0$. This removes any static electric
offset. Multiply each temporal weight by its left vector and
sum to give one array $W$.

For **every** candidate $g\ge0$, apply $W$ to the displayed
recurrence. Its measured scalar residual is $a+gb$.
If the weights on the independent opening and terminal meters
are $P+gQ$, the variance is $3\|P+gQ\|^2$. Compute it after
combining modes, retaining all correlations. The required
inequality

$$
(a+gb)^2\le 3z^2\|P+gQ\|^2
$$

is quadratic. Intersect all 21 sublevel sets on the entire
positive ray including zero. Use $z=4.18907$ rounded up from
the two-sided 1% family cutoff over 17 histories and 21
directions. Each history gets its own gain. The reference
values choose directions only. [Receiver 79](test_wave.py)
checks the intervals by a separate spatial eigenproblem,
time contrasts and quadratic roots.

The intersection is empty on L1-990026, 990047, 990071,
990073, 990089, 990113, 990154 and 990156, and on the earlier
example L1-910326. The earlier example was highlighted in a
previous search. The sixteen fresh histories were used to design
these follow-up tests. The error allowances apply to these
specified comparisons and do not cover arbitrary model search.
Nonempty intersections give no guarantee of fit on other tests.

## 2b · The independent crossing obstruction

All 17 histories contain a signed exchange across a centroid
chord of length $1/3$. If the charge makes that journey
during a write, $d\ge1/3$. The induction comparison alone
excludes $g\ge1/9$ in sixteen histories, including L1-910326.

The same geometry gives a separate exact obstruction if the
homogeneous field update must be bounded for **all** vacuum
initial data. Take a mode of $M_1^{-1}C^\top M_2 C$ with
eigenvalue $\rho>0$. Its explicit recurrence requires
$d^2\rho<4$ for that boundedness. At equality there is a
linearly growing solution. [The finite proof](Step.lean)
also checks the reduction of the two updates to the mode.
Numerically the largest eigenvalue is 40.36962, so the
stability limit on $d$ is 0.31478. The [integer interval
calculation](certificate.py) uses the parent icosahedral Gram
entries, normalized midpoints and a single trial vector.
It gives a Rayleigh quotient above 39 and **every** neighboring
centroid distance above 0.324. Hence $d^2\rho>4$ for a causal
step even on the shortest crossing. This argument needs
admissibility of the vacuum mode. It does not imply that
the observed source excites it.

### Gravity and the electric norm

In this particular field space the comoving electric energy
at unit radius and unit flux calibration is
$X^\top M_2 X/2$. The smallest eigenvalue of $M_2$ is about
0.74490. Thus a candidate conversion for the [energy bound](VOLUME.md)
at radius $R$ and flux unit $e$ is
$\mu=6 e^2\lambda_{\min}(M_2)/R$, since the energy scales
as $e^2/(aR)$. That example uses normalized directions for
motion. The centroid obstruction uses the distinct centroids
specified above. Neither geometry is measured by the phase.
The failed vacuum prediction prevents using this construction
to claim gravity. A finite flux reconstruction, a physical
stress and the response of a light beam remain distinct premises.
The [compact phase test](COMPACT.md) keeps induction and
intensity separate.

### How much disagreement must a correction remove?

A follow-up [distance calculation](gap.py) uses the recorded
[wave contrasts](wave.json). For each source direction all the
electric error weights lie in the plane spanned by $P,Q$. A
standard Gaussian projected onto that plane has norm at most
$c=\sqrt{2\log(17\cdot21/0.01)}$ except for probability at most
$0.01/(17\cdot21)$. This protects all gains together, including
one chosen after looking at the measurements.

Raise the standardized cutoff in the quadratic intersection test
until a gain can survive. For every cutoff $z>c$ still excluding
all gains, **every** solution with the given source differs from
the ideal electric history in Euclidean norm by at least
$\sqrt3(z-c)$. To see this, for each gain take one violated
direction. The noise accounts for at most $c$ standard errors.
Cauchy–Schwarz then bounds the remaining discrepancy by the norm
of the change in the electric history times the norm of its
detector weights. The same bound allows arbitrary static offsets.

[Five histories](gap.json) give positive limits under this stricter
comparison. On 990026 the limit exceeds 2.56 over all measured
edges and cuts together. The squared distance divided by 12
exceeds 0.546 there. This is a cost of discrepancy in the signal
norm. It is neither energy transferred to an extra sector nor a
lower bound on one particular edge. A zero limit can occur even
when the fixed-gain tests exclude every gain.
