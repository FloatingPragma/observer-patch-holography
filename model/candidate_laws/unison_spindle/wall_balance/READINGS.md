# What does each observer resolve?

## 2a · The measured power

From the [settled inbox](README.md) take the low angular projections
of the closing electric meter and the next opening average.
The [projection](power.py) uses only the received layout and the
reported values. It never advances the magnetic field. The
[ball calibration](../dipole_clock/INTERIOR.md) supplies the
map from electric units to scalar units.

Let $P_t$ denote the conditional mean, $a_t,b_t$ the two electric
estimates. Condition on all public comparison differences and
transactions. With no feedback the sensors have independent
Gaussian errors of variance three per projected coordinate.
The opening difference used in the comparison is independent
of the average. The stop and the selected labels use no meter
errors under this conditioning. Every paired label is used.
The final closing has no matching opening. This is a test of
**classical means** with the law's detector errors. A quantum
stress defined by a different distribution needs another test.

For degree $j$ and $N$ paired labels the squared norm
$\sum_t\|a_t+b_t\|^2/6$ is noncentral chi-square with
$(2j+1)N$ degrees of freedom and noncentrality
$\frac23\sum_t\|P_t\|^2$. The corresponding difference is
central. With $q_j$ the radial wave number, $B_j$ the canonical
gain and $j_j$ the spherical Bessel function, the angular mean
of $f_j^2$ at each label is $c_j\|P_t\|^2$ where

$$
c_j=\frac{j_j(q_j)^2}
{4\pi B_j^2\int_0^1 r^2j_j(q_j r)^2\,dr}.
$$

The two gains $c_1,c_2$ are 0.0133152 and 0.00609564. Invert the
noncentral distribution for the time average. Budget 1% family
error across 20 histories and three pools, two bands, both tails
for the power and the noise difference, and the upper tail for
the initial blank. Minimum control tails are 0.0532 on differences
and 0.0209 on blanks, above the cutoff 0.00004348.
The crossed estimate is $c_j\sum a_t\cdot b_t/N$.

| [Panel](power.json) | Paired labels | Dipole interval | Quadrupole interval | Quadrupole crossed estimate | Required directional norm divided by coupling |
|---|---:|---:|---:|---:|---:|
| Neutral | 1,717 | [0.04985, 0.06570] | [0.02557, 0.03388] | 0.02922 | ≥ 0.04902 |
| Unconditioned | 891 | [0.05337, 0.07621] | [0.02930, 0.04143] | 0.03575 | ≥ 0.05617 |
| Fresh | 1,638 | [0.06128, 0.07859] | [0.02781, 0.03651] | 0.03191 | ≥ 0.05331 |

All twenty histories resolve a dipole. Nineteen resolve a
quadrupole. On L2-730097 the quadrupole interval includes zero.
The final column is the [conditional focusing prediction](SOURCE.md)
for the first two angular bands. It is a lower bound for a
time average of weighted directional norms. It is not a measurement
of curvature.

## 2b · A small ball centred on each station

The [small-ball lemma](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2535)
concerns the boundary of a local geodesic ball in the observer's
rest frame. Write $L$ for the radius of the flat comparison ball
at the same volume. With zero vacuum reference the leading area
deficit is $4\pi L^4 G_{TT}/15$. The [Lean coefficient](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean)
uses the geometric expansion as a premise. The ball is local
to the station and extends on both sides of the wall. Its size
must lie within the [common neighbourhood](COLLAR.md).

Take the derivative at zero coupling $g$ of the leading deficit
divided by $4\pi L^4/15$. In the supplied family this derivative
is the flat improved energy density. At a sample use the field
and its one-sided free acceleration, preserved by the
[analytic interpolation](COLLAR.md). In wall time $u$,

$$
\mathcal E
=\frac12 f_u^2+\frac16(|\nabla_\Omega f|^2+\beta^2 f^2)
+\frac13 f(q_1^2f_1+q_2^2f_2),\qquad f=f_1+f_2 .
$$

Here $f_r=-\beta f$ at zero coupling, and
$f_{uu}=-q_1^2 f_1-q_2^2 f_2$. This holds at the sampled labels.
Other interpolations could change the acceleration there. The
detector gives no independent measurement of that second derivative.
The [acceleration control](MOVING.md) reverses the sign and
motivates the comparison between moving frames.

Drop only the nonnegative kinetic term. After angular averaging
the lower bound is
$\sum_j[(j(j+1)+\beta^2)/6+q_j^2/3]\langle f_j^2\rangle$.
The positive [integration rule](stations.json) turns this into an
average over the 320 stations. The lower bounds averaged over
labels are 0.2450, 0.2724 and 0.2821 on the three panels.

**Separate observers.** At direction $n_i$ define the row $v$
mapping the eight mean electric coordinates into $f$, the row $w$
mapping them into $-f_{uu}$, and $D$ mapping them into the tangent
gradient. Keep the complete signed quadratic form

$$
W_i=(D^\top D+\beta^2v^\top v+v^\top w+w^\top v)/6 .
$$

The nonzero eigenvalues are −0.00791743, 0.02189671 twice and
0.21280593. Ignoring the negative direction would bias the sign.
The [reader](areas.py) rotates the actual two-meter average into
these spaces. Divide each squared sum by 1.5 and invert the
noncentral distribution with $N,2N,N$ degrees of freedom. For
the negative term use the **upper** power bound. Use one-sided
tail $0.01/(20\cdot320\cdot4)$, paying for both gradients even
though they are combined. The 99% statement covers all station
comparisons in this test simultaneously. It includes detector
noise under the hypotheses. It excludes uncertainty in the
physical calibration and in the field model.

| [History](areas.json) | Paired labels | Smallest lower bound over stations | Home 0 | Home 319 |
|---|---:|---:|---:|---:|
| L2-730100 | 604 | 0.0214 | 0.0684 | 0.1318 |
| L2-741171 | 665 | 0.0486 | 0.1504 | 0.0972 |
| L2-741175 | 700 | 0.0186 | 0.1302 | 0.0786 |

Values are rounded. These are the three histories where **every**
station resolves the sign of its own time-averaged leading coefficient.
The [independent calculation](independent.py) uses edge singular
vectors, Legendre kernels, an analytic two-dimensional diagonalization
and a different noncentral inverse. All 6,400 classifications agree
with [maximum discrepancy](independent.json) below $1.5\times10^{-12}$.

The OPH [finite tensor bound](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
needs the independently established area change at fixed volume,
the entropy reading in the same units and stationarity, with
their finite errors. Predictions of the rest-frame deficit alone
supply none of those independent checks. This application does
not use the different driven preparation of the paper's
[central theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2983).
