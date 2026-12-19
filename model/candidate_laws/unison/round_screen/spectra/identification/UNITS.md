# Can material transfers and fluctuations set the same clock scale?

**2a · Two estimates of the Unison Arc step.** Home 0 and the last
home compare signed transfers and fluctuations during drift. Both
estimates use the [response calculated from two runs with shared
noise](IMPULSE.md). The fluctuations also require the specified
relation between detector precision and recoil. With these inputs
both estimates give a step near one third. On levels 3 and 4 both
readings distinguish a doubling or halving of the step even when all
the single-launch rate predictions stay fixed. These are dynamical
units of the instrument. A transported proper clock remains open.
Arc is the reference law. The final law has not been found.

The [separate settlements](STANDARDS.md) test both readings with
uncertainty in the response.

[Reader](units.py) · [Results](units.json) · [Tests](test_units.py) ·
[Preparation and replay](IMPULSE.md#replay)

## What ambiguity does the experiment address?

Suppose a common positive step $h$, a signed side difference $G$ and
a uniform positive pin gain $m$ describe the two meters. Multiplying
$h$ by $k>0$ and dividing both gains by $k$ preserves the entire
[impulse response](IMPULSE.md). It fixes $C=hG$ and $a=hm$.
The experiment withholds $h,G,m$, detector precision $s$ and the chart.
The signs and units of the reported transfers, the noise relations
below and the [Arc form of the kicks and drift](../../../candidate.py)
are assumptions. Test a separate common calibration at each level.

Use the symmetric part of the measured $K=C^TC+a^2 I$ on that level.
For one side $ij$ assume $C$ takes a positive multiple of
$y_i/w_i-y_j/w_j$, with $w_i>0$ common to the incident sides.
Then $Cw=0$. Connectedness implies a one-dimensional null space.
Consequently $a^2$ is the lowest eigenvalue and $w$ is its positive
unit eigenvector. The squared multiplier on side $ij$ is
$-K_{ij}w_iw_j$ by the off-diagonal entry. Conversely these rows give
the required off-diagonal entries and the action on $w$ fixes each
diagonal. This proves uniqueness under the stated instrument and
support hypotheses. Only relative corner weights are determined.

Use the first paired launch for this calibration. Reserve the other
three unforced histories at each level for both measurements. Compare
the two received copies, using each shared origin once. Take consecutive
blocks of three active writes starting with the first. In each block
use the first two for the transfer measurement and the third for drift.
A last pair counts even without a third write.

## How a transfer changes a rate

Use maximal sets of nonadjacent corners by increasing address.
Write $Y$ for rates, $Z,U$ for closing side and pin readings, and $F$
for signed transfers at the next opening. At each selected corner
take the indicated entries of

$$
 D=Y_{t+1}-Y_t+C^T Z_t+a U_t,\qquad f=C^T F_{t+1}.
$$

The [two half kicks](RESTORING.md) see the same position.
With unit transfer coupling, $D=qf+e$ with $q=1/h$.
At corner $i$ the error variance is

$$
 V_i=(1+K_{ii})/s + sK_{ii}/(2h^2).
$$

Two rate errors contribute $1/s$. The closing imprecisions contribute
$K_{ii}/s$ and two half recoils supply the final term. Condition on
allocation and the stop. Under the independent Gaussian meter model
the selected errors are independent. Distinct stars share no edge,
successive pairs share no rate, and the opening contrasts determining
allocation are independent of these errors.

Stack all entries. Estimate $\hat q=f^TD/(f^Tf)$. Let $N$ be the
sample size, $S=\|D-\hat q f\|^2$ and $\rho$ the largest selected
$K_{ii}$ divided by the smallest. For $N>2$ and nonzero $f$ use radius

$$
 t_{N-2,1-\alpha/2}\sqrt{\rho S/((N-2)f^Tf)} .
$$

Indeed $V_{\max}/V_{\min}\le\rho$ for any common positive noise
coefficients. Write $e=V^{1/2}z$ with independent standard normals.
The numerator $f^Te$ uses only the direction $V^{1/2}f$.
The squared residual is the minimum over $u$ of
$\|V^{1/2}(z-uV^{-1/2}f)\|^2$. It dominates $V_{\min}$ times the
squared projection of $z$ on any $N-2$ dimensional space orthogonal
to both $V^{-1/2}f$ and $V^{1/2}f$. That projection is independent of
the numerator, giving the stated Student bound. This calibration
uses only a variance ratio, without inserting a measured recoil size.

## How far a detector fluctuates during drift

Use a separate maximal matching of sides in lexicographic order.
Let $L,H$ be the two opening copies. For each selected side $i$ take
the entry of $X=Z-(L+H)/2-CY$ in the third write. The unknown rate
cancels including any motion inherited from the earlier writes.
For $B_i=\|C_{i,:}\|^2/2$ and $A_i=2+B_i$ the variance is

$$
 \operatorname{Var}X_i=A_i/s+B_i s r^2,\qquad r=1/h.
$$

The two position errors contribute $2/s$ and the rate error $B_i/s$.
The last term follows from the drift recoil covariance $sI/2$ before
applying $G=C/h$. The matching removes shared endpoint noise.
Conditional on allocation and exact calibration the residuals use
fresh noises disjoint from the transfer measurement.

Estimate $s$ from all half contrasts $(L-H)/2$. Their sum of squares
times $s$ is chi-square with one degree per contrast. Their magnitudes
are independent of the allocation signs. With $E_i$ the sum of squared
$X_i$ over retained drifts, the statistic

$$
 \sum_i E_i/(A_i/s+B_i v),\qquad v=s r^2
$$

is chi-square with one degree per selected side and drift at the true
parameters. Invert both central intervals. The second statistic increases
with $s$ and decreases with $v$. Bound $v$ below using the lower $s$
and upper quantile and above using the upper $s$ and lower quantile.
Intersect with $v\ge0$. Divide the endpoints by the opposite limits
on $s$ before taking square roots. An empty set records rejection.

## What the two observers find

Use $\alpha=0.05/15$ for each of the three intervals at each of five
levels. A union bound gives at least 95% simultaneous coverage for
this fixed procedure under the stated laws of noise and allocation
and exact response calibration. The procedure was designed on public
data. This calculation omits choice of analysis and floating point
error in the matched calibration. The intervals below round outwards.

| Level | Transfer entries | Drift entries | Precision $s$ | Transfer $q$ | Fluctuation $r$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 12 | 12 | 0.2611–0.4222 | −6.104–13.072 | 0–19.429 |
| 1 | 60 | 76 | 0.2969–0.3613 | 1.123–6.019 | 0–10.312 |
| 2 | 4,116 | 7,296 | 0.3276–0.3351 | 2.174–4.024 | 0–4.041 |
| 3 | 35,316 | 64,800 | 0.3323–0.3349 | 2.493–3.427 | 2.341–3.509 |
| 4 | 923,838 | 1,702,592 | 0.3332–0.3338 | 2.862–3.198 | 2.910–3.138 |

At level 4, inverting each reading gives steps 0.3127–0.3494 and
0.3187–0.3436 respectively. The installed $s=h=1/3$ survives all
comparisons. Changing the sign of the transfer reverses only the
first reading on the [separate 96-write prefix](test_units.py).
A doubled step at fixed response and unit transfer would give
$q=r=1.5$. Compensating the transfer gain alone restores $q$ and
leaves the second reading at 1.5.

**2b · What remains tied.** The instruments share a response calibration
and the declared meaning of one unit of recoil. A simultaneous change
of both standards can preserve both readings. In particular these
measurements alone cannot identify seconds or establish the rate of a
freely carried clock relative to another path. The
[private hand test](INTERVAL.md) checks an additional proposed
identification. The [signal comparison](RANGING.md) checks event order
and delays on delivered records.
