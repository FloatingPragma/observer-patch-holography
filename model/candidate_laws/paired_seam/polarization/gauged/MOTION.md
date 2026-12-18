# Can another observer find the missing occupation?

Observer 0 removes one fermion into a local reference. After 80 gates
on its conversion clock, a second receiver two contacts away should
report a larger deficit than at release. The receiver can also conceal
its occupation count. The other observers can predict that count from
its flux and four spectator readings.

This is a finite prediction for the [cyclic link law](README.md).
Choose the declared electric axis, retain both spins and remove from
the first weak component. Its link residue is $+3$, so the missing
occupation carries $-3$. Use magnetic price $\beta=64$ and electric
price $\kappa=0.00005$ during flight. These choices give a resolvable
test on four sizes. They were selected using the bounds below.
They are independent of any measured particle mass. With both
prices set to one the same stability argument is inconclusive.

Run the [report](__main__.py) with
~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged
~~~
Each sphere's entry gives the wiring digest, preparation, energy
costs in generator units, local clock interval, threshold, band and
receiver bounds. These are inequalities on the physical Hilbert
space and calculated probabilities. The report uses no measured
flight counts.

## 2a · What the receivers should compare

Use the same [wiring and signed resolutions](README.md) for all
batches. Observer 0 and the two receivers agree on a release label.
The controller supplies matched gates. Receiver one lies on gateway
zero. Receiver two takes the next cyclic gateway after the return
contact. At each receiver compare the chosen component's mean
occupation on an undisturbed batch with its mean conditional on
successful removal. Keep failures in a separate record. The success
probability averaged over the four equally likely settings is one half.

| Level | Route | Initial deficit at second receiver, at most | Later deficit at second receiver | Probability outside the isolated band, at most |
| ---: | --- | ---: | ---: | ---: |
| 1 | 0 → 16 → 12 | 0.000071 | 0.03797 to 0.03839 | 0.00000579 |
| 2 | 0 → 64 → 48 | 0.000084 | 0.04645 to 0.04718 | 0.00003075 |
| 3 | 0 → 256 → 192 | 0.000115 | 0.02436 to 0.02618 | 0.00021127 |
| 4 | 0 → 1024 → 768 | 0.000164 | 0.00535 to 0.01456 | 0.00153421 |

Deficits are differences of counts and can be signed. These intervals
include the calibration, ramp and electric errors. Use the same
simultaneous absolute error of $10^{-7}$ on calibration means as
in the [free comparison](../README.md).
For actual receiving batches with $N$ independent samples per mean
and $m$ such means, allow another
$8\sqrt{\log(2m/\alpha)/(2N)}$ on each difference at total risk
$\alpha$. This uses the range zero to four and conditions on the
accepted sample count. It requires fresh independent releases and
an outcome rule fixed before inspecting the receiver.

At a remote home, measure incoming minus outgoing electric flux
and the four other components. Given the [calibrated residues](README.md#two-readings-with-no-charged-reference),
the [reader](mobile.py) tries all five possible counts for the
withheld component. Exactly one satisfies the divergence equation
because the nonzero residue is invertible modulo thirteen. This
recovers individual records, including failed launches. A component
with zero residue leaves all counts tied. A disagreement on unblinding
would falsify the joint apparatus or the constraint. This second
instrument follows the same conservation law. The delayed deficit
itself requires the dynamical calculation below.

## 1 · How the observers prepare the field

Choose the counter sign with the [ballot comparison](../README.md#preparing-the-ordered-sector).
Start with two low local slots filled per component and zero electric
flux. This neutral product obeys Gauss at every home. The preparation
requires these slots, flux resets and a controller. The more general
ungauged reservoir reset would also have to balance local charges.

Set the electric price to zero during preparation and calibration.
With hopping off, measure every face curl. In the connection basis
zero electric flux gives equal amplitudes for all assignments.
Conditional on the readings the amplitudes are equal on that fibre.
The [correction](flat.py) visits a spanning tree of the dual graph
from the leaves, shifting a shared link to clear each leaf and
passing the residual to its parent. The root clears because the
oriented sum is zero. Retain the readings and the applied shifts.
The procedure preserves Gauss. It requires external work to change
the loop energies and record the results.

On the connected sphere the incidence of oriented face boundaries
has rank one less than the number of faces, by the dual tree.
Euler's count makes this the full cycle rank. Zero curl therefore
leaves one orbit of vertex rephasings. For each matter vector with
the specified total charge, include the reference and sum the
gauge copies of the zero connection and the vector with equal
normalized amplitudes. Copies with distinct connections are
orthogonal. Constant rephasings act trivially by total neutrality.
This is an isometry onto the physical flat subspace.

At zero electric price gauge-invariant local number instruments and
the matter evolution intertwine under that isometry with the free
instruments and evolution. Charge-changing operations must include
the matching reference at 0. Thus the [16,384-gate ramp](../README.md#turning-on-transport),
three parity calibrations and occupation clearing comparison apply
on this preparation. Use the cleared batch to calibrate the common
gate. Its 80 repetitions span $8\pm0.000018$ local conversion units.
The switch to nonzero electric price occurs at release in both
the removal and comparison batches. Keep the magnetic price on.

## How much can the filled sea gain from changing the flux?

A bound proportional to the size of the whole sphere can swamp the
cost of one loop. Instead count how many homes can detect each
changed face. In either uniform sign the filled energy per component
at fixed connection is $-\mathrm{tr}\sqrt{m^2+T^2}$ with $m=8,12$.
Put $b=\max_i\sum_j |(T^2)_{ij}|$. This is independent of the link
phases by the [two-step test](README.md#1--what-the-link-carries).
For $z=2x/b-1=\cos\theta$ write

$$
 \sqrt{m^2+x}=A(1+\rho e^{i\theta})^{1/2}
                  (1+\rho e^{-i\theta})^{1/2},\qquad
 A=\frac{\sqrt{m^2+b}+m}{2},\qquad
 \rho=\frac{\sqrt{m^2+b}-m}{\sqrt{m^2+b}+m}.
$$

For $j\ge1$ the absolute coefficient of $\cos(j\theta)$ is at most
$2A|\binom{1/2}{j}|\rho^j$. Indeed in the product of the binomial
series all further terms at that frequency have sign opposite
to the leading term. Their absolute sum is bounded by the first
term times $1-\sqrt{1-\rho^2}$.

The diagonal at home $x$ of the degree $j$ Chebyshev polynomial
in $2T^2/b-I$ uses closed walks of at most $2j$ hops. Every edge
in such a walk touches the ball of radius $j-1$ about $x$. Count
all these edges and their ends. The [wiring check](flat.py) verifies
that the faces wholly included have count equal to the cycle rank
on this connected subgraph, for each home and $j=1,\ldots,8$.
They are independent because they form a proper subset of the sphere
faces. If their curls vanish, every contributing phase cancels.

Let $N_j$ be the largest number of such subgraphs containing any one
face. On level 4 the counts are $0,0,6,12,24,36,54,72$. For the
remaining orders use all $n$ homes and sum a geometric tail. Each
diagonal changes by at most two and each home has two spins.
The possible reduction per nonzero face is bounded by

$$
 C=\sum_{\mathrm{components}} 8A\sum_{j\ge1}
       N_j|\tbinom{1/2}{j}|\rho^j.
$$

This gives $C<0.038,0.079,0.297,1.124$ respectively. Every nonzero
face costs at least $\beta/(2F)$ with the [cyclic price normalization](README.md#1--what-the-link-carries).
There must be at least two such faces in a nonflat configuration.
Hence the net cost is at least $\gamma=\beta/F-2C$ whenever positive.

## Which part of the signal is stable?

Fix the chosen sign and all five component numbers. Compare the
half-filled sector and the sector with one removal and compensating
reference separately. Write $P$ for the physical flat subspace,
$L$ for the number of links and $H$ for the generator after release.
Its compression to $P$ is the free generator plus $\lambda=\kappa F L$.
A single shift makes nonzero curls. Distinct signed shifts send
the flat subspace to mutually orthogonal spaces since two distinct
links cannot border the same two faces. Therefore

$$
 \|(1-P)HP\|=\nu=\kappa F\sqrt{L/2}.
$$

Inside $P$ use either the unique filled sea or the entire $2n$
dimensional space of single removals in the designated component.
Call this smaller projection $R$. In the second case the energy above
the flat sea lies between 12 and $12+w$, $w=\sqrt{12^2+b}-12$.
Use $w=0$ in the first case. Extra pairs in the flat subspace
cost at least 16 above the corresponding lower end. A nonflat
configuration costs at least $\gamma$ above that end because any
removal still costs at least 12. On the entire complement of $R$
drop the positive electric operator, including the terms connecting
flat and nonflat configurations. This places its compression at
least

$$
 d=\min(16,\gamma)-\lambda-w
$$

above the **upper** end of the compression to $R$. The subtraction
of $\lambda$ applies to both alternatives. Min-max puts exactly
$\operatorname{rank}R$ low eigenvalues below this separation.
Their spectral projector $R'$ commutes with the full evolution.

The off-diagonal coupling from $R$ has norm at most $\nu$.
For any isometry $V$ of the low eigenvectors with energy matrix $D$,
the component $X=(1-R)V$ solves
$H_\perp X-XD=-(1-R)HRV$ with $H_\perp$ the complementary compression.
The solution is the integral of the right side between
$e^{-u H_\perp}$ and $e^{uD}$ for $u\ge0$. The norm of the integrand
is bounded by $\nu e^{-ud}$. Thus $\|(1-R)R'\|\le\nu/d$.
The reverse angle is equal since the ranks agree. Completing the
square on the two subspaces bounds the lowering of the minimum
by $\nu^2/d$. This gives the [threshold correction](mobile.py)
after subtracting the two minima. The common $\lambda$ cancels.
The [profile proof](README.md#can-a-different-counter-profile-cost-less)
excludes a cheaper minimum in other profiles. The isolation of the
**whole band** is only claimed within the invariant preparation
and number sector.

On level 4 the 10,240 removal states are separated from the rest
of that sector by at least 7.748. Calibration and both minimum
corrections place the transfer threshold between 11.99959 and
12.01109. This is the least energy in the sector relative to the
ground energy. An individual launch can excite higher frequencies.

If the ramp misses the free ground with probability at most $p$,
its distance from a suitable ground vector is at most $\sqrt{2p}$.
Retaining the four launch choices coherently for the bound and
conditioning on their common average success doubles the **squared**
distance bound. Hence after removal the probability outside $R'$
is at most $(2\sqrt p+\nu/d)^2$ for all durations under the fixed
generator. This statement concerns the spectral band, not the
continued occupation of any one home.

## Predicting the withheld count

The [sparse forecast](flight.py) uses the calibrated mixing interval
and the gate interval from separate batches. For centres $m,t$ and
$E=\sqrt{m^2+T^2}$ apply the three kernels
$e^{it(E-m)}(1,T/E,m/E)$ to both launch spins. Sum squared moduli
over the three kernels and both endpoint spins, then divide by
four. This is the [free deficit](../hole.py) with a common phase
removed.

The code uses 80 Chebyshev samples on the squared kinetic interval
$[0,b]$. On the ellipse of radius two in the rescaled variable the
real part of $E^2$ is at least $m^2-b/8$ and its imaginary part
has magnitude at most $3b/8$. Thus the phase modulus is bounded
by $\exp(3tb/(16\sqrt{m^2-b/8}))$. Include the factor $1/E$ where
used and bound the final $T$ multiplication by $\sqrt b$. For
each scalar kernel with resulting bound $B$, the contour formula
bounds coefficient $j$ by $2B\,2^{-j}$. Aliasing the tail into
the sampled coefficients costs at most another tail, giving
$8B\,2^{-80}$. The code checks this against $10^{-12}$ and adds
$10^{-10}$ for arithmetic. The latter is a numerical allowance.
The tests compare with direct propagation.

With lower mixing $m_-$ put $E_*=\sqrt{m_-^2+b}$. For half-widths
$\Delta m,\Delta t$ the norm error of the normalized launch is
at most

$$
 \sqrt2\left[
 \Delta m\left(t_{\max}(1-m_-/E_*)+\frac{1}{4m_-}\right)
 +\Delta t(E_*-m_-)\right].
$$

Differentiate the phase $t(E-m)$ and the negative projector, whose
derivative has norm $|\lambda_T|/(2(m^2+\lambda_T^2))$ on a kinetic
line. The normalization costs $\sqrt2$. Apply the error to the
square root of each predicted deficit before squaring.

Finally compare the evolution of the actual ramped vector in $P$
with the evolution generated by $PHP$. For initial distance $a$
to the corresponding ideal launch in $R$, the amplitude outside
$P$ is at most $u(t)=2\nu/d+t\nu a$. The first term follows by
splitting the ideal launch between $R'$ and its complement. For
the difference of the initial vectors integrate the coupling from
$P$ once. Integrating the return into $P$ gives a vector error
$v(t)\le\nu t(2\nu/d+t\nu a/2)$ there. The receiving number commutes
with $P$ and after centring at two has norm two. Its error is at
most $4v(t)+2u(t)^2$. Add this for the two batches, with
$a=\sqrt{2p},2\sqrt p$ respectively, and include the earlier
[finite ramp error](../README.md#effect-on-the-withheld-reading)
for free evolution. No receiving count enters the prediction.

The [tests](test_mobile.py) also diagonalize a different instrument
with three parallel links, one active hop and two independent fluxes.
They compare the actual separation, mixing angle, shift of the
minimum and receiving error with the block bounds. The single-contact
calculation without loops cannot make those checks.

## 2b · What remains tied

The same projection predicts motion at zero electric price. The
present intervals alone cannot resolve the small electric change
in the delayed count. The local shift comparison distinguishes the
link assignments. It requires its own calibrated operations.
The delayed count concerns a deficit relative to a reference still
at the launcher. A [second release](BALANCED.md) removes the reference
and lets all four deficits travel. Longer-range binding, independent local clock rates,
three-dimensional propagation and a species identification remain
open. Neither a charge assignment nor a persistent band identifies
an electron.
