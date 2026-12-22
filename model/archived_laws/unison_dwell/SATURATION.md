# Counter shares approach one half at late writes

**1 and 2a · Prediction for the ideal unlaunched Counter law.**
After settlement, home 0 and the last home compare the delivered
rates and replay [the counters](counter.py). Count matched active
writes on the originating journals, excluding relay and seal traffic.
Write \(q_i(t)\) for the count at corner \(i\) after \(t\) such writes
and \(d_i(t)=1-q_i(t)/(2M)\) for the share available to the next write.
Take the supplied [round chart](../unison/round_screen/geometry.py),
\(n=2^L,\ h=s=1/3,\ M=\lceil R/(h\sqrt{3/2})\rceil\), and actual
settlement count \(T\).

For any fixed polynomial horizon \(H(n)\), with probability tending
to one as \(n\) grows, simultaneously for all corners and
\(0\le t\le \min(T,H(n))\),
\[
 \min\{M,0.037\,t\}-O(\sqrt n\log n)
 \ \le\ q_i(t)\ \le\ \min\{M,t\}.
\]
The probability bound is uniform conditional on **any** load path,
including the stop, under the independent allocation-sign construction
below. A stop at zero still gives only the opening. Since \(M/n\to
\sqrt{15\sqrt3/(2\pi)}<2.04\), for every reached \(t\ge56n\)
in that horizon,
\[
 \boxed{\qquad 0\le d_i(t)-1/2=O((\log n)/\sqrt n).\qquad}
\]
For the random opening and independent orders of the
[duration theorem](DURATION.md), all writes through any prescribed
\(56n\le H=o(n^2)\) occur with probability tending to one. Thus
the conclusion applies, for example, through \(n\log n\) without
selecting long histories. The constant 56 is sufficient, with no
claim that it locates the transition.

A home's per-write hand advance, calibrated as \(\pi/6\) times the
mean of its three shares [before the new decisions](reserve.py),
therefore approaches \(\pi/12\) uniformly for writes whose preceding
count lies in this late interval. A persistent order-one contrast of late shares
would contradict the result in probability. This leaves room for early
spatial variation, accumulated phase differences over long gaps,
resets and small-scale gradients. It gives no bound on a continuum
curvature or a conversion to proper seconds. It supplies no numerical
error for the [small spheres](BOUNDARY.md).

## One busy report despite adaptive control

Fix the opening loads, order and allocation signs. The common
position signal cancels in the contrast and the remaining noises
are independent of these choices, as in [the measurement
calculation](MEMORY.md#the-instrument-being-approximated). Integrate
out every other report except the rates. Conditional on the rates
through the previous write the next vector is Gaussian. Its
covariance \(S\) follows the [rate predictor](read.py). Indeed the
past selects the next linear Gaussian operation, and the posterior
after reading a linear observable with independent Gaussian error
is Gaussian again. The mean may depend strongly on the past. We
never condition this prediction on a future controller history.

For any ordering within a write, after revealing earlier coordinates
the conditional variance at \(i\) is at least \(1/(S^{-1})_{ii}\),
the variance given **all** other coordinates. For a Gaussian of given
variance the probability of \(|y_i|\ge\sqrt6\) is smallest at zero
mean. We show that, after five startup writes and sufficiently far
inside each parent face, this probability is at least \(0.17\),
uniformly over the revealed values.

### A short covariance lower bound

For rate \(j\ge6\), start at write \(j-5\) just after the drift
and its position recoil, before the closing kick. Replace the
covariance there by zero and run the same predictive recursion up
to \(j\), with the coefficients of the actual past, obtaining
\(S_0\preceq S\). This comparison is algebraic. Congruences and
noise additions preserve order. For any direction the posterior
variance is the minimum over linear estimators of the pre-measurement
variance of the residual plus the estimator's error from independent
imprecision. Each such cost increases with the input covariance.
Hence conditioning also preserves the order, including for singular
inputs. In particular \((S^{-1})_{ii}\le(S_0^{-1})_{ii}\).

Use sites whose distance from a parent boundary is at least
\(\lceil\sqrt n\rceil\) mesh edges. Along any sequence of such sites
take a subsequence with convergent planar position and local share
\(d\). On every fixed ball the chart converges to the affine
triangular lattice given by the derivative of radial projection.
This follows by Taylor expansion on a parent face with uniformly
nondegenerate projected triangles. By [the counter
bounds](COUNTER_BOUND.md), the coefficients over these five steps
converge locally to the same \(d\in[1/2,1]\), the diagonal curvature
term vanishes and the pin vanishes. In particular the local kick
matrix tends to \(dG^TG\) on that lattice.

This local limit also holds for the diagonal of \(S_0^{-1}\).
All basic matrices have uniformly bounded norm by the chart bound
\(\|G^TG\|\le2\Gamma<25\), the bounded shares and the finite number
of steps. All inversions in the recursion and the last inversion
are of rate covariances bounded below by \(3I/2\) from imprecision.
On such a common compact spectral interval approximate each inverse
uniformly by polynomials. For any fixed precision, finitely many
matrix products of finite range now suffice, with error controlled
in operator norm by continuity of these bounded operations. Their
diagonals depend on only a fixed ball. Taking the local limit and
then removing the polynomial errors proves the assertion. The
subsequence argument makes any strict bound below uniform over
interior sites, times and feedback histories for large \(n\).

### Exact inequality for five rate innovations

On a tangent Fourier mode let \(\lambda\in[0,25]\) be the symbol
of \(G^TG\). A closing and following opening kick have combined
rate recoil variance \(\lambda/6\). Each drift adds position
variance \(1/6\). Let \(X,C,P,H\), divided by a common \(B\), be
position variance, cross covariance, latent rate variance and
the determinant of the covariance. Start with all four zero and
\(B=1\). Write \(a=3/2,\ f=d/3,\ g=\lambda f\). Five times apply
\[
 (P,H)\leftarrow(P+\lambda B/6,H+\lambda X/6).
\]
Between successive applications use the following simultaneous
updates, one line at a time,
\[
\begin{aligned}
 (X,C,P,H,B)&\leftarrow(aX+H,aC,aP,aH,aB+P),\\
 (X,C,H)&\leftarrow(X+2fC+f^2P+B/6,C+fP,H+P/6),\\
 (P,C)&\leftarrow(P-2gC+g^2 X,C-gX).
\end{aligned}
\]
These are the rate observation, drift and combined deterministic
kicks. The first kick on zero covariance has no effect. Each
denominator is positive.

The [rational certificate](saturation.py) checks \(P/B\ge2\lambda/5\).
The polynomial \((P-2\lambda B/5)/\lambda\) has bidegree \((8,16)\).
Bisect both intervals \([0,25]\) and \([1/2,1]\). On each of the
four rectangles substitute the affine parametrization by \([0,1]^2\).
For its power coefficients \(c_{uv}\), the Bernstein coefficients
\[
 \sum_{u\le i,v\le j}c_{uv}
 \frac{\binom iu\binom jv}{\binom8u\binom{16}v}
\]
have overall minimum \(183/1280>0\). The Bernstein basis is
nonnegative and sums to one. This proves the entire rectangle
bound, including the zero mode by continuity.

### Spatial precision and a product lower bound

Use the same barycentric lattice indices at each tangent. Radial
projection from a parent plane at distance \(\rho\) from the origin
has differential of norm at most \(1/\rho\), attained isotropically
at its centre. Thus every tangent is a linear contraction of the
centroid lattice up to a rigid motion. The normalized finite-element
energy on each affine lattice is the integral of squared gradients
times a common constant divided by the uniform lumped area. Under
the contraction the area Jacobians cancel and the inverse transpose
on gradients can only increase their norms. Applying this on periodic
cells to Fourier waves, then using continuity, gives
\(\lambda\ge(6-A)/\ell^2\), where \(A\) is the triangular adjacency
symbol and [the centroid spacing](PATCH.md) satisfies
\(\ell^2<1.21\).

The limiting inverse diagonal is the Fourier average of
\(1/(a+P/B)\). With \(b=a+2.4/1.21,\ r=0.4/(1.21 b)\) this is at most
\[
 \frac1b\left(\sum_{j=0}^9 r^j N_j+
                      \frac{(6r)^{10}}{1-6r}\right)<0.312.
\]
Here \(N_j\) counts length-\(j\) walks back to the origin, the
average of \(A^j\), and the remainder uses \(|A|\le6\). For large
\(n\), \(\sqrt{3(S^{-1})_{ii}}<0.968\). The Gaussian busy probability
is therefore at least \(\operatorname{erfc}(0.968)>0.17\). The code
bounds the complementary error function from below by integrating
the degree-six upper Taylor polynomial for \(e^{-u}\) at \(u=x^2\)
and using \(2/\sqrt\pi<1.129\).

Reveal the rates in chronological order with any fixed within-write
order. Use a fresh uniform number to choose the conditional busy
bit, then sample the conditional reading on that side. The same
number below \(p=0.17\) gives independent Bernoulli successes, each
forcing an actual busy report. The construction concerns the joint
law. The independent numbers are auxiliary to the proof. The
observers require only their actual reports.

## How neighbour support makes the counts grow

Trace a path backwards from a target counter through the independent
successes. A stay on a success gains one. A stay or a move to a
neighbour at any other step costs at most one. If \(U_j\) is the
cumulative gain of the first \(j\) backward steps with \(U_0=0\),
then for any path of length \(l\) the [clipped recurrence](counter.py)
gives
\[
 q_i(t)\ \ge\ \min\{U_l,\ M+\min_{0\le j\le l}U_j\}.
\]
Indeed every step contributes a lower bound of the form
\(\min(M,q_{\rm previous}+\text{gain})\), and all starting counts
are nonnegative. The estimate is simultaneous over paths. Choosing
a witness path retrospectively does not modify the controller.

Work first on an infinite triangular grid of independent bits.
Begin a cycle by spending one step regardless of its bit. After
\(j\ge1\) spent steps inspect the next layer in the ball of
\(B_j=1+3j(j+1)\) reachable sites about the cycle start. Stop at
the first \(j=F\) with a success. Among these sites choose the
longest consecutive run of successes starting there, breaking ties
uniformly. Move to that site within the \(F\) spent steps, then
stay for its \(S\) successes. Test successive layers only at sites
whose runs are still alive. The layer on which the last candidate
fails is the **first spent step of the next cycle**. No later layer
has been read. This detail gives independent identically distributed
cycles by freshness and translation invariance.

Put \(w_j=(1-p)^{\sum_{k<j,\ k\ge1} B_k}\). Then
\[
 E F=\sum_{j\ge1} w_j,\qquad
 E S=\sum_{j\ge1}w_j\sum_{r\ge1}[1-(1-p^r)^{B_j}].
\]
The [exact bounds](saturation.py) use \(B_j\ge19\) for \(j\ge2\)
in the cost tail and just \(j\le3,\ r\le5\) in the reward.
They give \(EF<1.280,\ ES>1.378\) and
\((ES-EF)/(ES+EF)>0.037\). Both lengths have exponential tails,
since \(\Pr(S\ge r)\le p^r\sum_j w_jB_j\).
The endpoint displacement per cycle has mean zero by symmetry
and norm at most \(F\).

For a target use \(l=\min((t-5)_+,56n)\) steps. Extend the proof
grid by independent bits outside this time window and the available
interior sites. Put \(D=\sqrt n\log n\). With failure probability
\(O(n e^{-c\log^2 n})\) per target, the first \(56n+1\) cycle
lengths are each at most \(D\), and all partial sums of centred
cycle gains, lengths and displacement coordinates have magnitude
at most \(D\). Indeed for a centred increment with exponential
tails its log moment generating function is at most \(Cu^2\)
near zero. Use both signs of \(u\) of order \(D/n\) with a small
constant, then sum the bounds over prefixes. The unfinished cycle
costs at most \(D\) more. Consequently every prefix has
\(U_j\ge0.037j-O(D)\) and the path stays within \(O(D)\) hops
of its start.

For targets more than a sufficiently large fixed multiple of
\(D\) from the parent boundary the path therefore uses only
interior sites before truncation. The clipped estimate proves the
claimed lower bound there since \(56(0.037)>2.04\). Every other
site, including the twelve exceptional vertices, lies within
\(O(D)\) hops of such a target by moving into an incident parent
triangle. The deterministic neighbour difference of at most two
transfers the bound. A union bound over \(10n^2+2\) sites and
polynomially many reached writes finishes the proof. The upper
bound follows from the unit step limit.

## The last report and the entire settlement

With the random opening and service assumptions of
[the duration bound](DURATION.md), \(T/n\to\infty\) in probability,
and [the settlement theorem](../unison/SPEC.md#settlement-and-independence-of-dispatch)
gives finite \(T\) almost surely at each level. There is no need for
a polynomial upper bound on \(T\) for the following comparisons.

For each fixed load path the single-target-time proof uses only the
last \(56n\) updates and has the same error bound at **any** reached
\(t\ge56n\), after a union bound over sites. This applies also at the
load-selected \(T-1\) and \(T\) whenever they are late enough.
Thus both the last used share and the final replayed share approach
one half uniformly over sites in probability. Put
\(e(t)=\max_i|d_i(t)-1/2|\). As \(0\le e(t)\le1/2\), linearity gives
on each path of positive length
\[
 E\!\left[\frac1T\sum_{t=0}^{T-1} e(t)\ \middle|\ \text{load path}\right]
 \le \frac{28n}T+O((\log n)/\sqrt n).
\]
The average therefore tends to zero in probability, by first
restricting to \(T/n\) larger than an arbitrary large constant,
then applying Markov's inequality. An empty journal has no average
and its probability tends to zero. In particular the cumulative
shares through every prefix, divided by the **total** length \(T\),
approach half the prefix fraction uniformly over prefixes and homes.
This concerns sums computed from rates. The hand does not preserve
an unwrapped phase through its resets. No claim of simultaneous
pointwise accuracy through an arbitrarily long random horizon is needed.

## Verification and scope

Run the [finite checks](test_saturation.py) with
`python -m pytest model/candidate_laws/unison_dwell/test_saturation.py`.
They exercise the exact inequalities, compare the recursion with
a direct joint Gaussian calculation and check clipping on the
smallest sphere. The asymptotic argument is a mathematical proof
with those finite checks. It uses ideal Gaussian meters throughout.
The [finite-memory comparison](MEMORY.md) has a separate capped
domain. The result neither assumes a stable switched homogeneous
propagator nor extends the [opening field limit](PATCH.md) to
these late measurements.
