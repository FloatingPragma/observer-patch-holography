# Which comparisons test a detector with memory?

**2a · [One release](README.md) · [Exact check](memory.py)**

Suppose A, B and C keep several earlier trips when deciding what number to report at each entrance. Which correlations would still rule out a stationary reversible explanation of that number?

* With data through lag ten, use **all ten** autocorrelations. Each is necessary in the worst case. At least one must differ from the reversible prediction by **0.00955429** or more after normalization.
* If the observers keep a second tour, compare **lags 20 and 21** alone. They give the opposite ordering to the reversible prediction.

This extends the [binary test on one trip](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/release/README.md). Its two short comparisons exploit the restrictions on that detector. The results here allow any real report that repeats every 21 P entrances and varies within the tour. This includes fixed functions of a finite history of the repeating trip records once that history is available. An absolute counter, a detector with a separate changing memory or an unrepeated part of the opening need not satisfy this condition.

## What is compared

Pick the same report at every entrance, subtract its mean over the tour and divide by its positive standard deviation. Call the resulting series $f_i$. Use equal weight on 21 consecutive origins and form

$$
c_j=\frac1{21}\sum_{i=1}^{21} f_i f_{i+j},\qquad c_0=1.
$$

These are exact averages on one measured tour. The [replay](memory.py) uses actual entrances 28–69 on each of twelve books. It never wraps a record into a missing observation. A stochastic model tested here must reproduce the correlations as expectations. A single finite sample from a stochastic model need not equal its expectations.

The proposed explanation has a stationary self-adjoint Markov operator $K$ per entrance and the report is the same real function of the current record in that model. It can include hidden variables. Reversibility must apply on the space carrying that report. For example, a causal filter of a reversible process need not itself have this property. The spectral theorem for a self-adjoint contraction gives the candidate normalized correlations

$$
m_j=\int_{-1}^1 \lambda^j\,d\mu(\lambda)
$$

with a probability measure $\mu$. Negative eigenvalues are allowed.

## Why ten lags and how much error?

Since $c_{21-j}=c_j$ and the centred sum is zero,

$$
1+2\sum_{j=1}^{10}c_j=0.
$$

For the reversible correlations the same sum is at least the minimum of $g(\lambda)=1+2\sum_{j=1}^{10}\lambda^j$. For nonnegative $\lambda$ it is at least one. For $\lambda=-t$, $0\le t\le1$,

$$
g(-t)=\frac{1-t+2t^{11}}{1+t}.
$$

The unique minimum occurs at the positive root $r$ of $11r^{10}+10r^{11}=1$ by differentiation. Thus

$$
\max_{1\le j\le10}|c_j-m_j|\ge d=\frac{g(-r)}{20},
\qquad 0.00955429323<d<0.00955429324.
$$

**No lag can be left out of this window.** For any $k$ from one to ten, select two measured triples separated by $k$ entrances. Report 1 at one, $-1$ at the other, zero elsewhere. Its normalized correlations at the first ten lags are zero except $c_k=-1/2$. Independent resampling gives the other nine exactly, even with the same one-point distribution. Each triple is distinguishable from the readers' preceding issues. All 210 unordered pairs per release are checked.

### The bound is sharp over real reports

Take the reversible two-sign chain with probability $(1-r)/2$ of staying on its current sign. Then $m_j=(-r)^j$. Set $c_0=1$ and $c_j=c_{21-j}=(-r)^j-d$ for $1\le j\le10$. It suffices to realize this as a cyclic autocorrelation.

The constant Fourier coefficient vanishes by the definition of $d$. At $\theta=2\pi k/21$ with $1\le k\le20$, putting $z=-r$, the unnormalized Fourier coefficient is

$$
1+2\sum_{j=1}^{10}z^j\cos(j\theta)+d
=\frac{1-z^2-2(1-z)z^{11}\cos(10\theta)}
{1-2z\cos\theta+z^2}+d.
$$

Multiply by the denominator and use $\cos(11\theta)=\cos(10\theta)$. The numerator is at least $(1+r)(1-r-2r^{11})>0$ since $r<3/4$. For each mode take the real symmetric Fourier amplitude of $f$ to be the square root of 21 times this coefficient, using zero at the constant mode and the inverse transform with factor $1/21$. Orthogonality gives exactly $c_j$. The readers can assign that real number to each of the 21 distinct triples. This sharpness concerns correlations alone.

## Two later lags

Every reversible prediction has $m_{20}\ge m_{21}$ since $\lambda^{20}(1-\lambda)\ge0$. Every nonconstant repeating report has $c_{21}=1>c_{20}=c_1$. In fact $c_1$ is a weighted mean of $\cos(2\pi k/21)$ on the nonconstant modes by the same Fourier calculation. The gap is at least $1-\cos(2\pi/21)$. A single cosine attains it. The comparison excludes the stipulated transfer on this entrance clock. It gives no proper frequency or quantum origin for the signal.

Run `python3 -IBS memory.py` to check both inequalities, the omitted-lag examples, a two-trip detector and the rational enclosure for $d$.
