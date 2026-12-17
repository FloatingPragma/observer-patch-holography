# How much can H and Y learn from waiting?

**2a · Two first-hit histograms are enough.** On the five-dimensional
delivery space, exact survival probabilities through H's 13th and Y's
12th appointments determine every later detector probability, even
for coherent mixtures. Stopping both at 12 leaves a real ambiguity.
Using the first 15 appointments at both receivers, the
[replay](wait_operator.py) predicts all 64 later observed frequencies
within .000015. No letter, route, proportion or incoherence assumption
enters that forecast.

**2b · Scope.** The observers compare two ensembles with the same
preparation. Their records determine effective one-delivery measurement
statistics. They do not identify the route of an individual offer,
a proper tick, a light ray or a common metric.

## Two tests of the same delivery

Use the [World fork 204 registration](material_rate.md) and
[station](../../research/holography/common/settled/stationprobe/README.md).
The [receipt](wait_operator.json) gives the Level 202 manifest, extract
and homes. Add 1600534000 to the suffixes in DBACXZUTHY order. The
archive fixes the opening and priorities. Enrollment, successful stock
preparation, matched copies and repeated local tests are supplied.
These are simulated follow-ups. Retain every completed launch.

Start immediately after both exposures with one neutral on DBACXZUT.
Append a neutral at H and apply the HY split. This is an isometry $J$
into the 45 unordered placements. Let $U$ be one complete release list
UT/BA, CU/TH/BD, CX/HY, XZ/AC, with slashes separating layers.
At each local HY appointment test only H, or on separate copies only Y.
The last layer commutes with both questions. Stop at first presence,
without identifying which neutral, or at 23 misses. For the empty-seat
projector $P_i$,

$$
 M_{i,n}=(P_i U)^n J,\qquad E_{i,n}=M_{i,n}^* M_{i,n},\qquad
 S_i(n)=\operatorname{tr}(E_{i,n}\rho).
$$

Here $\rho$ represents the repeatable delivered statistics. First hit at
$n$ has effect $E_{i,n-1}-E_{i,n}$ with $E_{i,0}=I$.
`effects()[i,n-1]` returns the full eight-seat matrix for H then Y.
`columns()` gives the six [exposed deliveries](../row_26/UNTAGGED.md),
centre then plus, each in $d,b,z$ order. The detector formula works on
all eight seats. The inference below requires support on their span.

With the original six weights the operators reproduce all 184
[observed rates](material_rate.json) within .000029. The
[coherent control](blind_wait.md) keeps the sharp pair tables and mean
delivery price yet reverses the middle loading contrast. At 19 the
operators give +.00016037 at H and +.00004958 at Y.

## The first sufficient deadline

Let $R(X)$ list the trace of a Hermitian input difference $X$ and its
two survival sequences through the indicated stops. Exact bounds are

| H | Y | $\lVert X\rVert_F \le c\lVert R(X)\rVert_2$ |
|---:|---:|---:|
| 13 | 12 | 4000 |
| 23 | 23 | 270 |

The [integer test](test_wait_operator.py) uses each turn
$[(1-i)I+(1+i)\mathrm{Swap}]/2$ after removing the common electric
phase. It checks every entry of all 46 effects against the generator
replay. The centre and plus sums $d+b$ agree. Keeping the three centre
columns and subtracting the centre projections from four times each
of plus $d,z$ gives orthogonal columns $A$ of squared norms
$t=(1,1,1,4,6)$. Their independence and the sum relation give dimension
five exactly.

Write $X=A B A^*$ for Hermitian $B$. In coordinates of its diagonal,
then real and imaginary upper triangle, the squared Frobenius metric
$G$ is diagonal with weights $t_i^2$ and $2t_it_j$ twice. For both
rows the test proves $c^2R^T R-G>0$ by fraction-free elimination.
After multiplying by $2^{52}$ it rounds every entry down and subtracts
$25I$, covering the operator norm of rounding. All pivots stay positive.

At the first visit $E_{H,1}-E_{Y,1}=I/2$ on all eight seats. Thus
trace plus both histories through 12 have rank at most 24. H's next
answer raises that rank to 25. A missing traceless direction gives two
valid mixtures by small opposite perturbations of the uniform mixture
on the span. These agree through 12 and differ at H13. Any other
fixed reader predicting both full laws for arbitrary mixtures on this
span must also distinguish all such inputs. This is a minimum for
these two waiting schedules, with no assumption that every mixture
can already be prepared.

## Forecast from observed prefixes

For each of four signed settings, retain only H and Y survival counts
through 15 from the [same first-hit samples](material_rate.md). Compute
each later effect as a linear combination of trace and the 30 earlier
effects by a pseudoinverse on the span. Round coefficients to multiples
of $2^{-30}$. The integer check bounds each resulting probability bias
by $10^{-6}$ for **every** normalized input there. Each residual coordinate
is below $10^{-7}$, and normalizing the five orthogonal columns only
shrinks entries. The following are forecast contrasts
$1000[S_+(n)-S_-(n+1)]$ with simultaneous upper error allowances.

| Receiver | 16 | 19 | 22 |
|---|---:|---:|---:|
| H loading | 1.122 ± .065 | −1.178 ± .077 | 2.074 ± .039 |
| Y loading | 3.399 ± .201 | −.350 ± .194 | .550 ± .166 |
| H transfer | 5.894 ± .065 | 2.867 ± .077 | 4.460 ± .039 |
| Y transfer | 8.744 ± .201 | 4.296 ± .194 | 4.180 ± .166 |

This retrospective split withholds the later outcomes on each trial.
The early and late records are dependent. The bands target the true
contrasts. They use only prefixes and independence across deliveries
and banks. Loading excludes [pure affine retiming](material_rate.md)
at either receiver. Transfer passes this sign check only.

For each predicted stop, a trial scores the sum of its bank's
coefficients through its last recorded miss, capped at 15. Let $b$
be the score range and $v$ the empirical variance with denominator
$N=2^{30}$. Put $L=\log(2\cdot4096/10^{-6})$, $u=\sqrt{L/(2N)}$.
Hoeffding on the mean and the squared deviation from the true mean
bounds the variance by $v+(u+u^2)b^2$. Sum the four independent bank
bounds for a contrast to obtain $V$. Bernstein then gives
$\sqrt{2LV/N}+2L\max b/(3N)$ plus two operator bias allowances.
The union budget covers the 128 score pairs of bounds and 12 contrasts,
including exploratory prefix lengths 13 through 15. Failure probability
is below $10^{-6}$ conditional on the matched apparatus and source.
Calibration drift and leakage off the span require independent checks.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.wait_operator"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_wait_operator"
~~~
