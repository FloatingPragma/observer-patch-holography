# Two phases from one home's own incoming words

[Hinge Pairs](README.md) · [Plan](PLAN.md) · [Preparation](clocks.py) · [Reader](phase.py) · [Checks](test_pairs.py)

**2a · OPH-09.** A home on a prepared disk identifies two frequencies from its first ten even sums and reads a later interval without knowing the later window's position or gain. Moving one reversal per home from one group of disks to the other moves both frequencies. Their two principal rates do not scale alike. This is a local clock for a finite sequence of deliveries. The final law remains open.

## What is supplied

The controller prepares six disjoint regular disks of radius 30 on a complete Level 5 sphere with root 0. First signs on a pilot calibrate each [regular chart](../hinge/packet_clock/FIELD.md). The tree touches each home there on exactly one side. The [preparation](PLAN.md) puts the same sign pattern on the first half of each chart, with a modulation of period three on just one parity. On three disks reverse the tree sides before repair. Repair restores them. First returns confirm the launch sums $Q=6$ and $Q=8$ throughout the corresponding disks. The controller checks these facts. They never enter the clock reader.

| Release | Homes 832, 1856, 2880 | Homes 3840, 8000, 10048 |
|---|---|---|
| [14130252](pair_clock_14130252.json) | $19/25,13/25$ | $43/49,37/49$ |
| [14130253](pair_clock_14130253.json) | $43/49,37/49$ | $19/25,13/25$ |
| [Hinge Corners control](../hinge_corners/pair_clock_14130252.json) | $19/25,13/25$ | $19/25,13/25$ |

The entries are the two **measured cosines per pair of arrivals**. The second release exchanges which group receives the extra memory. These are repeated interiors with changed exteriors. The data cover thirty arrivals, so the complete dependence region of each centre stays within its disk. The experiment supplies the initial alignment and which arrivals to pair at each home. No value or report from another home enters that home's frequency calculation.

## Why these two phases occur

In normalized units let $F_n$ be the sum of the three corner means at even arrival $2n$ and $U_n$ the sum of the nine incoming **external** words then. At $n=0$ the equal initial inputs give $U_0=3F_0$. With uniform input count $d$, the [elimination of lanes](README.md#2a--what-the-two-comparisons-measure) gives

$$
F_{n+1}+F_{n-1}=(2I+4A^2/d^2)F_n,\quad
F_1=(I+2A^2/d^2)F_0,\quad
U_{n+1}+U_n=dF_{n+1}+(6-d)F_n .
$$

Here $A$ is the signed sum over the three neighbours. For the last identity, sum $x_{t+2}+x_t=2WE m_{t+1}+2E m_t$ over the external lanes and corners. Replace twice the signed sum from neighbours by $d(F_{n+1}-F_n)$. This uses the corner sum and works with the two hidden local exchanges and any number of opposite pairs.

On the first chart half put $B=A^2+3I$. By [squaring the signed translations](../hinge/packet_clock/FIELD.md), on each parity after multiplication by $(-1)^{a+b}$, $B^2$ is six minus the triangular sum on doubled coordinates $(a,b)$. This local identity may be evaluated on the periodic continuation of the prepared region. That continuation supplies no sphere readings.

* The constant part on each parity has $B^2=0$, hence $B=0$ by symmetry on a periodic cell of even periods. At the centre the constant part is $-Q/3$ by the three signs $+,-,-$.
* The remaining modulation is on the even-even parity and sums to zero over the three residues of $a-b$. Its triangular sum is minus three times itself, so $B^2=9I$. Each term in $B$ changes parity. Thus at the centre the contributions from $B=3$ and $B=-3$ are equal, each $2Q/3$.

The spatial values $x$ of $-A^2$ are therefore $3,0,6$ in these three terms. Write $c_x=1-2x/d^2$ and $\phi_x=\arccos c_x$. A unit coefficient contributes $\cos(n\phi_x)$ to $F_n$. For positive $x$ it contributes

$$
3\cos(n\phi_x)+(d-3)(c_x-1)\frac{\sin(n\phi_x)}{\sin\phi_x}
$$

to $U_n$. Substitution checks both the initial condition and the sum of successive terms. For $x=0$ the contribution is three. Thus the home sees five components. The same calculation applies with $d=5$ throughout on the control, even where the launch sum is eight.

## Recover the phases with no input gain

Use only the first ten local even sums $Y_n$ in raw units. Solve for a monic order-five recurrence by the five shifted equations. Each matrix has full rank. The constant term of its polynomial gives $-H^5$ where $H$ is the gain per pair. Substituting $Hz$ and dividing by $H^5$ leaves

$$
(z-1)(z^2-2c_3 z+1)(z^2-2c_6 z+1).
$$

The [reader](phase.py) checks this form and recovers both cosines by sum and product. Every one of the eighteen local records predicts the last five even sums recursively. The recovered gains are $315^2$ and, on Hinge Corners, $5^2$. The known launch and gain are used only to score this inference.

For any window of five consecutive even sums divide entry $j=0,\ldots,4$ by $H^j$. Resolve on the constant and the cosine and sine of each frequency, with sine divided by $\sin\phi$. The five roots are distinct, so the five coefficients are unique. Divide by the nonzero constant coefficient. This cancels both an unknown window start's gain and a common nonzero multiplier. For a pair $(a,b)$ of normalized coefficients, translating the window by $n$ gives

$$
a'=aC+bS,\qquad b'=bC-(1-c^2)aS,\quad
C=\cos n\phi,\quad S=\sin(n\phi)/\sin\phi .
$$

The transformation preserves $(1-c^2)a^2+b^2$. Compare a measured pair with the predicted pair by their inner product in this metric divided by the original squared norm. For a translation by $t$ this comparison is $\cos(\phi(t-n))$.

**The precise time statement.** The two angles have irrational ratio. Their unit complex phases lie in distinct quadratic fields, with square roots of $-66,-114$ for $d=5$ and $-138,-258$ for $d=7$. If two nonzero integer powers agreed, the common value would lie in the intersection, the rationals. A rational point on the unit circle is $1$ or $-1$. Neither phase is a root of unity since its rational doubled cosine is not an integer. Indeed the sum of a root of unity and its inverse is an algebraic integer.

On actual integer shifts in the tested window the two cosine deficits vanish at the measured offset only. Under a further hypothesis the [common random time theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) gives more. Suppose both pairs average the displayed continuous rotations with **the same distribution of elapsed time**, a constant background and fixed gain. Each deficit then integrates $1-\cos(\phi(t-n))$, a bounded nonnegative function. Their simultaneous zeros force that time to equal $n$ almost surely. The discrete repair supplies neither this continuous interpolation nor independent proper time. Sampling also leaves phase aliases outside the principal convention.

## Resolution and controls

For each home the reader locates all eleven five-entry windows at offsets 0 through 10, even with a multiplier of $-7$. Mixing each window with its successor at equal weight after gain correction gives two strictly positive deficits at the original offset. With the gain fixed, normalize each window by its maximum absolute value. The minimum infinity distance between distinct windows, allowing either sign, exceeds 0.18 in every record. Thus errors below 0.09 in these normalized entries still permit unique comparison to exact templates over that range. The windows overlap. No uniform error tolerance for arbitrarily late recurrences follows.

For a separate rate check, assume the gain and pairing are exact. Normalize the first ten corrected values by their maximum absolute value. Let $v_i$ be their successive differences. With $p=2(c_3+c_6)$ and $q=-2-4c_3 c_6$,

$$
v_{i+4}+v_i=p(v_{i+3}+v_{i+1})+qv_{i+2}.
$$

The [rational checks](test_pairs.py) on rows 0 and 2 give inverse infinity norm below 74 and $\max(|p|,|q|)<5$. If a second exact two-tone record differs by at most $\epsilon=10^{-8}$ per normalized entry, the matrix error is at most $6\epsilon$ and the right side changes by at most $4\epsilon$. The coefficient error is bounded by $74\cdot34\epsilon/(1-74\cdot6\epsilon)$. Substitution at both ends of radius $1/5000$ about each cosine preserves opposite signs in $4u^2-2pu-q-2$. Alternating cosine series bounds on those intervals give the following bounds on the **loaded rate divided by the unloaded rate**.

| Spatial value | Principal rate ratio | Bound under the specified errors |
|---|---:|---:|
| 3 | 0.70682 | above 0.705 |
| 6 | 0.69827 | below 0.700 |

Thus one affine change of clock cannot account for both at the same detector settings. This test concerns the principal rates at finite sampling. A separate definition based on the centered difference would give $5/7$ for both.

## A constraint on further memory changes

Require, more strongly, a principal phase ratio exactly $5/7$ over an open spatial band at fixed chart scale. Write $\lambda$ for the loaded phase factor per **single** delivery. The unloaded spatial relation is $x=25\sin^2\theta$, with loaded angle $5\theta/7$. Suppose a nonzero polynomial $P(x,\lambda)$ describes this branch. For $z=e^{i\theta/7}$,

$$
P\big(25(2-z^{14}-z^{-14})/4,z^5\big)=0 .
$$

This Laurent polynomial vanishes on an arc, hence everywhere away from zero. For generic fixed $\lambda$, its five fifth roots give five distinct spatial values since 14 and 5 are coprime. For generic fixed $x$, two reciprocal values of $z^{14}$ give 28 distinct $\lambda$ values. Thus $P$ has degree at least five in $x$ and 28 in $\lambda$ after clearing negative powers. These bounds are attained algebraically by $2\lambda^{14}T_5(1-2x/25)-\lambda^{28}-1$, where $T_5(\cos t)=\cos(5t)$.

In particular, changing the coefficients of a single rational function $x=f(\lambda)$ can never achieve this exact ratio on an open band. This rules out that approach even if two selected frequencies could be tuned. It imposes no such degree requirement on approximate agreement, another spatial variable or a different limiting rate.
