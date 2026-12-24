# Can a clock conversion survive a different calibration at every home?

The [archive test](CALIBRATION_PLAN.md) asks whether electrical
distinguishability changes either of the free rotations. Use
[Spindle](../README.md) and [Loom](../../unison_loom/README.md)
separately. The final law remains open.

## 1 · Which hand is being timed?

Each receiver, 0 or 319, has the opening differences and the
transaction words at both ends of a contact. Trace the hand
back through all exchanges in one report. Keep it when it
began this report newly prepared or just reset. The starting
home can differ from the reading home. Include every such sign
up to the 24th report or settlement. This question leaves the
rate during longer waits open.

Compute the signed changes in the three closing means at
the **starting** home from the disclosed settings and transfers.
Let $P$ be the sum of their squares. The [first calculation](exposure.py)
uses signed changes of load and the two oriented ring forces
at each contact. Differencing successive reconstructed closing
means checks the result. Take $P$ from this report or from
the preceding one, with initial previous value zero.

The [two rate proposals](../OVERLAP_CLOCK.md) are

$$
r_e(P)=\exp(-P/48),\qquad
r_i(P)=\int_0^1\exp\left(-\frac{Ps^2}{24(1+s^2)}\right)\,ds.
$$

Use the original 32 point Gauss–Legendre prescription for the
integral. The rate based on the present report is retrospective.
The earlier impulse is available before the next free turn.
Identifying either statistical rate with a physical clock is
the hypothesis under test.

## 2a · Eliminating two arbitrary angles

From a reset the triplet splits into an invariant component
and one rotating through $u=\pi/6$ in Spindle. The doublet
turns through $v=(3+\sqrt5)u/2$. For Loom take $u=0$ and
$v=\pi/6$. The known port pulses, carries and final analyser
give three complex numbers $a,b,c$. The plus probability is

$$
|a+b\,e^{-i(ur+x)}+c\,e^{-i(vr+y)}|^2
  = d+\Re\big[Z_1e^{-ix}+Z_2e^{-iy}+Z_3e^{-i(x-y)}\big].
$$

Here $d=|a|^2+|b|^2+|c|^2$ and the three coefficients are
$2(\bar a b,\bar a c,\bar c b)$ times the phases at
$(u,v,u-v)r$. Let each starting home have its own $x,y$
across bookings. In a separate comparison, give each report
number its own angles across homes. These are two different
families. The latter can absorb any common drift by report.
Neither supposes a common time origin.

The [coefficient calculation](../clock.py) and a direct
rotation use different schedules and link implementations.
Sampling the two total angles along $(t,3t)$ places the three
cross terms at distinct frequencies up to sign, 1, 3 and 2.
Seven equally spaced samples recover the constant and all six
real coefficients of a one-turn hand. The sum of the absolute
Fourier discrepancies bounds the probability discrepancy
uniformly on the two-angle torus. This checks every retained
sign. The finite computation assumes the specified floating
point tolerance. The [tests](test_source.py) also follow the
path in reverse and compare the electrical predictions with
those of the full hands on a shipped settlement.

### A test that spends no signs on fitting

For one group let $p$ be the nominal probability ($r=1$,
no offsets) and $q=d+\Re\sum_jZ_j$. Choose a real weight
vector $w$ without seeing the answers. Regress $p-q$ on
the six real columns of $Z$ with weights
$1/(0.01+q(1-q))$. Multiply the residual by those weights.
Rescale the vector down if needed to give both possible
values of $1+w_i(B_i-q_i)$ a lower bound of 0.05, where
$B_i$ is one for plus and zero for minus.

Under conditional independence, the log of the mean of
the **product** of the factors is bounded by the sum of
their mean excesses, by $1+x\le e^x$. With
$C_j=\sum_i w_i Z_{ij}$ this gives

$$
\log \mathbb{E}\prod_i [1+w_i(B_i-q_i)]
\le \sum_j (|C_j|-\Re C_j).
$$

Indeed each unknown phase has modulus one. The bound also
holds for any three common moments in the unit discs under
independent answers. A fixed calibration shared across the
group can be conditioned on before applying the bound. The
normal equations cancel the columns in exact arithmetic.
The [implementation](calibration.py) subtracts the computed
bound in each group and a further
$10^{-6}(1+\sum_i |w_i|)$ for numerical error. The allowance
assumes absolute probability errors below $10^{-6}$ and
covers the observed cross-check differences. It is not
an interval proof for the simulator.

Sum the log factors less these corrections. For each tested
family the probability of exceeding $\log(16/0.01)$ is at
most $0.01/16$ by Markov's inequality. This covers two laws,
two groupings, two choices of report and two rates on the
pooled archive. The separate large panels describe stability.
The archive has served earlier comparisons. These risks
describe the specified detector law for a fixed analysis.
The [Lean calculation](Change.lean) checks the finite
product bound given the exponential inequalities.

### How much could the calibration change the gain?

As a sensitivity check, keep the same factors. Replace $r$
by $1+g(r-1)$, with a different common gain $g$ in each group,
and keep both arbitrary reference angles. For
$h_{ij}=(r_i-1)(u,v,u-v)_j$, each coefficient now acquires
a factor $\exp[-i(g-1)h_{ij}]$. If $|g-1|\le R$, add at most

$$
R\sum_j\left|\sum_i w_i Z_{ij}h_{ij}\right|
+\frac{R^2}{2}\sum_{ij}|w_i Z_{ij}|h_{ij}^2
$$

to the log mean bound in that group. This follows by the
linear expansion with remainder bounded by half the squared
phase change. Report the largest whole percentage radius up
to 100% still excluded. The same product serves every radius.
At the true maximum deviation this bound controls the risk
of excluding that deviation and thus any larger nested family.

## 2b · What survives the comparison?

Of 2,302,523 signs per law on [1,680 paired settlements](calibration.json),
1,259,375 follow one free turn. The two readings agree in both
deliveries. A separate computation of the phase response differs
by at most $1.43\,10^{-11}$ over the whole torus. The power
calculations differ by at most $6.22\,10^{-15}$. The cutoff for
the pooled log bound is 7.378 rounded up. Entries in parentheses
give the gain radius excluded around one. A dash means that the
test does not exclude the rate even at the specified gain.

| Report used for the impulse | Rate | Spindle by home | Spindle by report | Loom by home | Loom by report |
|---|---|---:|---:|---:|---:|
| Current | Endpoint | 103.71 (50%) | 102.34 (50%) | 27.02 (42%) | 26.49 (42%) |
| Current | Integrated | 21.24 (39%) | 21.01 (39%) | 5.79 (–) | 5.64 (–) |
| Previous | Endpoint | 118.92 (57%) | 81.57 (58%) | 32.08 (52%) | 21.39 (45%) |
| Previous | Integrated | 27.18 (54%) | 19.55 (51%) | 7.80 (4%) | 5.29 (–) |

On Spindle even an electrical correction reduced to 61% of its
proposed size throughout fails all eight pooled tests. The
separate panels of 768 starts show the same direction. For the
current integrated rate by report one panel gives 7.23, below
the pooled cutoff. On Loom the previous integrated rate by home
just crosses the pooled cutoff. The two larger panels give
3.91 and 2.77 separately.

The test permits fixed detector phase offsets and a specified
range of gains. A detector free to change both angles on
each reading can cancel the two proposed corrections exactly.
The distinction between local conversion and a flexible
apparatus must therefore be decided using restrictions on
the instrument. Agreement about the readings alone supplies
neither elapsed time nor an implication from stress to curvature.
