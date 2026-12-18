# Can a charged source change the neutral clock?

In the [uniform electric preparation](../timing/README.md) the
answer is **no**. In the fixed orientation the neutral component
factors from all four charged components and all links. Gauss
restricts only the latter factor. Ordering the neutral modes first
gives a tensor sum for the generator, since both parts are even.
For a fixed neutral preparation, changing the charged preparation
leaves every probability for a sequence of neutral instruments
unchanged. This follows by composing those instruments with the
factorized evolution and tracing out the second factor.

This exclusion allows arbitrary electric and magnetic prices. It
requires fixed appointments, the same invariant counter sector and
no conditioning on a correlated charged outcome. It rules out a
response to these sources **for this clock**. It leaves other
sectors, apparatus changes and joint readings open.

Here we change one interaction and ask two questions.

* Can an observer tell the change from a slower local instrument?
* Can observers still recover the mixing scale when each clock
  and each local interaction rate can differ?

The [report](__main__.py) gives a direct calculation on a cut
path, analytic bounds on four whole spheres, the wiring digests
and the unchanged comparison in each case.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged.lapse
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization/gauged/lapse
~~~

These are calculated consequences of two specified rules. The
[wiring](../../../../reciprocal_seam_v5/preparations.json) uses
release `20261203-electric-seams-v1`, seed 2026120113. All preparations
are new. No archived detector or Collider run supplied these counts.

## 1 · What changes on a contact

Use the [cyclic electric assignment](../README.md), both field
prices one, and prepare the uniform positive counter two. Let
$f(E_e)$ be the unit electric price on a link, with $f(\pm1)=1/2$.
Choose a dimensionless strength $s$ and define

$$
 d_x=\frac1{1+s\sum_{e\ni x}f(E_e)}.
$$

Multiply the on-site matter terms by $d_x$. For each Hermitian
matter hop $K_{xy}$ including its link shift use
$\{\sqrt{d_xd_y},K_{xy}\}/2$. Leave the electric, face and
counter terms unchanged. The anticommutator retains Hermiticity
even when the hop changes the cost. The factors are neutral
functions of electric flux. Products with the original terms
therefore preserve Gauss, component numbers and both invariant
uniform sectors. The hopping coefficient uses the links at both
endpoints. This extends the support of a single update.

Compare $s=0$ and $s=1$. The inverse cost and the symmetric
ordering are choices. The modified law needs its own ground
selection, band and preparation analysis. No previous gap or
particle identification transfers to it.

Prepare one fermion in each component and no others. Start the
four charged occupations at 0. For the changed source, instead
place one colour at the first contact A and give the link
$0\to A$ flux $-1$. Its divergence compensates $+1$ at 0 and
$-1$ at A. All other fluxes vanish. In both cases the source
has zero total charge and the fifth occupation serves as a probe.
On the changed preparation the two ends of the loaded link have
$d=2/3$ for $s=1$. The other homes have $d=1$. The source is
free to move after launch except in the specified calibration.

## 2a · Two readings on one local clock

In repeated preparations launch the neutral occupation at $x$.
The observer there records its negative $Y$ response after a
positive $Z$ launch, with zero outside the home, and the probability
of departure. On the full sphere average the two spins and the
two opposite launch parities, reversing the $Y$ payoff for a
negative launch. Write $h_x$ for the unknown exposure per local
tick, $k$ for the shift in ticks, $M$ for the common mixing before
the rate change and $T$ for the calibrated spin transport. Put

$$
 w_{xy}=\|T_{yx}\|_F^2/n_{\rm spin}\quad (y\ne x),\qquad
 J_x=\sum_{y\ne x} w_{xy},\qquad P_{xy}=w_{xy}/J_x .
$$

Set $w_{xx}=0$. In the initial flux word a neutral hop cannot
change a flux. Only the local $X$ term contributes to the initial
$Y$ slope. Only the neutral hops leave the home at first order in
amplitude. The other terms may change the source but their vectors
stay in the home subspace of the probe. Consequently

$$
 S_x(k)=2M d_x h_x k+O(k^2),\qquad
 B_x(k)=d_x\sum_y w_{xy}d_y\,h_x^2 k^2+O(k^3).
$$

The [reader](reader.py) forms
$R_x=2B_x''(0)/S_x'(0)^2=\sum_y w_{xy}d_y/(M^2d_x)$.
Both readings must use the same local gate within a preparation.
Its length cancels, even when it changes between preparations.
This cancellation also holds for the limiting derivatives under
a smooth clock reparametrization with positive initial slope.
The finite stencils below require regular ticks.

### A scale from one preparation

Use every home, without a second source or a clock unit beyond
the declared contact strength. Then $W d=M^2\operatorname{diag}(R)d$
where $W=(w_{xy})$. For **any** strictly positive vector $v$,

$$
 \min_x\frac{(Wv)_x}{R_x^+v_x}\le M^2\le
 \max_x\frac{(Wv)_x}{R_x^-v_x}.
$$

Apply the equation at the extrema of $v_x/d_x$. The code takes
a trial vector from the largest eigenvalue of the symmetric
problem using the midpoints of the intervals. Only the component
inequalities enter the bound. The [tests](test_lapse.py) also use
5.7, 11 and 13.2 with unrelated positive rates.

### A prediction with observer 0 withheld

Use two source preparations. Divide each changed $R_x$ by the
unloaded value to get $r_x=(Pd)_x/d_x$. This needs the relative
outgoing strengths, independent of their common unit. Set
$v=d/d_0$ and keep the readings from 0 sealed. For the other
homes $I$ solve

$$
 [\operatorname{diag}(r_I)-P_{II}]v_I=P_{I0}.
$$

With exact positive rates the maximum principle fixes the answer.
Indeed for any two positive solutions the ratio at each interior
home averages the ratios at its neighbours with strictly positive
weights on each contact. A maximum or minimum propagates to 0
on the connected wiring. Both must equal one.

For intervals, compute an upper vector using the lower endpoints
of $r_I$ and a lower vector using the upper endpoints. Increase
and decrease the right side by $10^{-11}$ respectively. Check
positivity, ordering and strict residuals of the stated signs.
The upper vector then has strictly positive image under every
allowed interior matrix. Scaling the columns by this vector gives
positive row sums and nonpositive off-diagonals. A negative
minimum cannot solve a system with nonnegative right side, so
the inverse is nonnegative. This proves both enclosures. If the
check fails, the rates remain unresolved. Finally predict
$r_0=P_{0I}v_I$. The one-preparation estimate of $M$ plays no
part in this prediction.

## 2a · What the finite instruments establish

### Direct calculation with a moving source

The [cut path](path.py) keeps homes 0, 16, 12 of level 1, one
spin per component and the on-site Wilson terms. This changes
the carrier and removes the face terms. There are $6^5=7{,}776$
matter words. Gauss fixes the electric word on a tree. The code
evolves all five occupations including the charged ones. The
two hopping phases can be removed by vertex rephasings.
The remaining Hamiltonian and launch word are real in that
basis, so $S$ is odd and $B$ even. Use the
[short-branch stencils](../timing/README.md#how-many-local-ticks-separate-a-launch-and-a-reading)
at 15 odd and 20 even shifts. A detector now acts on the whole
path. For a normalized pure launch with energy coefficients $a_j$,
the sum of absolute spectral coefficients is bounded by
$\sum_{ij}|a_i D_{ij} a_j|\le\|D\|_F$ for detector $D$.
The local parity and occupancy detectors have Frobenius norm
$\sqrt{2592}$. The row norm verifies phase at most 0.3 per
tick. In both tails the factor
$(\sin(0.3)/\sin(0.5))^{31}$ or smaller more than covers this
norm against the original coefficient bounds. The two
preparations use different ticks.

At contrast error $10^{-10}$ the last home relative to 0 reads
0.9993 to 1.0007 in the original rule and 1.498 to 1.502 in the
changed rule. The single-preparation estimates of $M$ lie between
11.998 and 12.002. Interchanging which of the three colour
occupations moves to A gives the same readings. Moving the
charged weak one instead changes the response.

Use the last home C to predict that change before reading it.
Its only neighbour A has the loaded link and C has none.
Thus $r_C=1/(1+s f(1))$. Solve this equation for $s$ on
the nonnegative branch, then predict $1/(1+s f(3))$ for
the weak source. With the new interaction the prediction lies
between 0.20 and 0.22 and meets the direct comparison at a
third tick length. This tests the dependence on charge magnitude.
The signs remain tied by the electric price.

At A read the colour occupation and the neutral weak probe in
the **same** changed-source trial. Their initial tilt slopes
give the weak-to-colour ratio 1.5 in both laws. Now count
transfer from A to 0 per squared tilt. The neutral hop leaves
both rates at $2/3$ when $s=1$. The colour hop clears the
electric cost and its amplitude uses the average of $2/3$ and
one, giving $5/6$. The ratio of colour to neutral transfer per
squared tilt changes from $1.5^2$ to $1.5^2(5/4)^2$.
Thus local clock agreement can coexist with different propagation.
Using a charged probe as a free ruler would miss the flux change.

### Two checks on the full sphere

The [full calculation](spheres.py) bounds the finite reader
about the **analytic initial coefficients** at every home. It
does not compute a many-body time history of the whole sphere.

1. With the source moving, bound the generator after dropping
   constants by $\Lambda=5(\|T\|_\infty+12)+2F L+2n_f$, with
   $L$ links, $n_f$ faces and $F$ the electric normalization.
   Each physical row has at most the ordinary absolute matter
   row sum per occupation. A hop has one allowed shift, with
   prefactor at most one. Add the maximum price for every link
   and face. Take $0.02\le2h\Lambda\le0.06$. For the Heisenberg
   step $U$ on observables let $D=U-I$. Then $\|D\|\le0.06$
   by integrating the commutator. The first and second derivatives
   in ticks are $\log U$ and $(\log U)^2$ on the short branch.
   Use positive shifts through 20, expanding in powers of $D$.
   The coefficients are $(-1)^{k+1}/k$ and
   $2(-1)^k\sum_{j=1}^{k-1}(1/j)/k$. Their magnitudes are at most
   one. Bound either omitted tail by $0.06^{21}/0.94$.
   Each $D^k$ costs at most $2^k$ times the contrast error.
   The bound uses a formal error of $10^{-28}$. This is an
   impractical sufficient resolution. The code propagates the
   error bound, without differencing floating-point observations
   at that precision.
2. In a separate calibration hold the electric word and the
   charged occupations fixed by disabling charged transport and
   face shifts. Retain all neutral hops and both spins. The
   neutral generator is $W H_M W$, with $W_{xx}=\sqrt{d_x}I$.
   Its norm is at most $\sqrt{M^2+\|T\|^2}$. Conjugation by
   parity $Y$ negates the generator, exchanges the two launch
   signs and leaves both detector axes for $Y$ unchanged.
   Consequently the averaged $S$ is odd and $B$ even. The
   [stencils](../timing/reader.py) apply with $0.014\le h\le0.016$
   and contrast error $10^{-10}$. For the signed response
   divided by two the sum of absolute spectral coefficients is
   at most two, by the sixteen launch and reception pairs each
   weighted by $1/8$. The four-mode return has bound four.
   This calibration preserves the two initial coefficients
   proved above. It changes subsequent motion.

Double the derivative error about each analytic coefficient
to enclose both the deviation of the estimator and its stated
interval. Divide by the shortest allowed tick or its square
when bounding those errors in $R_x$. Every comparison of the
path uses the calculated means instead and doubles the count
radius there. See the [finite count convention](../timing/README.md#2b--what-the-three-observers-agree-on).
The numerical margins on the sparse solves allow for arithmetic.
They are independent of sampling and are checked by residual.

| Level | A | Second receiver | $r_0$ predicted from other homes with the source held | Direct $r_0$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 12 | 1.35000 to 1.35021 | 1.350103 |
| 2 | 64 | 48 | 1.34633 to 1.34694 | 1.346633 |
| 3 | 256 | 192 | 1.34683 to 1.34842 | 1.347625 |
| 4 | 1,024 | 768 | 1.34765 to 1.35168 | 1.349650 |

The last column rounds the centres of separate intervals.
The [direct check](held.py) propagates the four launch modes
on each complete sphere at 0 with ticks 0.0147 and 0.0154.
The [tests](test_lapse.py) compare the intervals. On all levels
the relative rate intervals have width below 0.029. The
one-preparation scale lies between 11.999997 and 12.000003.
The selected positive counter and the weak port weights in the
candidate give 12. The reader receives neither number.

Changing only the local parity coefficient would give
$r_x=1/d_x^2$. The level 1 test feeds these alternate data into
the same reconstruction. They predict less than 1.001 at 0
while that observer would read over 2.24. A pure change of
local gate length instead leaves every $R_x$ unchanged.

## 2b · Does this clock measure gravity?

The second rule responds to the local electric price by design.
An equal multiplication of all $d_x$ cancels in $R$. Changes
of the calibrated transport can also mimic a rate profile.
No independent metric follows.

A further control reverses the $X$ parities of all four charged
occupations at 0 and keeps their initial flux zero. The difference
of mean source energies is $2(3\cdot8+12)=72$ because their
$Z$ means vanish. The two initial coefficients agree exactly.
On the cut path the later $Y$ response at 12 after 0.5 units
differs by about $2.58\cdot10^{-6}$ with the added interaction.
A second propagation checks the result. The source can separate
after launch and generate electric cost. In the original law
the neutral responses agree at every delay.

This excludes an interpretation in which the initial readings
alone determine all changes of source energy. It does not test
a gravitational field equation. The model still needs a source
coupling shared by independent instruments, a metric comparison
and a stable particle interpretation. The measured scale here is
a matter mixing in units fixed by the contacts. An electron mass
does not follow.
