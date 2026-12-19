# Could expansion dilute the source?

**A moving charge limits the dilution available during its next
crossing.** In a proposed comoving chart a larger scale factor
makes a fixed comoving step cost more time. The same scale factor
can lower the energy of a fixed flux. Requiring both readings
in one chart gives the following conditional bounds.

[Plan](VOLUME_PLAN.md) · [Measurement](volume.py) · [Comparison](volume.json)
· [Two-cut proof](Expansion.lean) · [Checks](test_volume.py)
· [Independent starts](sources.json)

## 1 · Which cuts enter

Receiver 0 uses its own sealed comparisons. The clock is the
[origin reference interval](../rest/ONE.md), expressed here as
one time unit, with light speed one. Supply the face directions
$n_h$ and locations $x_h=(n_h-n_0)/32$ of the earlier chart.
Assume the active labels are synchronous cuts in

$$
ds^2=-d\tau^2+a(\tau)^2d\mathbf x^2.
$$

This diagnostic does not fit $a$. In a write with no opposite
loss, a transfer exchanges a discrepancy with a single. If this
is causal transport between comoving positions and $a$ stays at
least at its opening value during that write, the largest moved
chord $p_t$ satisfies

$$
0<p_t\le \int_t^{t+1}\frac{d\tau}{a(\tau)}\le 1/a_t.
$$

Admit only cuts with such a transfer and no loss on the following
write within the tested window. Using just one chord can weaken
the limit if a carrier moves several times. Increasing the number
of delivered packets alone supplies no scale or crossing time.

## 2a · A signal independent of the static reference

Let $E_t$ be the ideal central electric readings, $c$ any one
time-independent offset, $K_t=\|E_t-c\|^2/12$. $K_t$ is in action
units. [The source comparison](SOURCES.md) separates a component
orthogonal to **every** charge gradient. Projecting onto those
41 directions and subtracting the time mean gives vectors $u_t$.
For $n$ admitted cuts the projected, centred meter norm squared
divided by three has a noncentral chi-square distribution with
$41(n-1)$ degrees of freedom and noncentrality
$\sum_t\|u_t\|^2/3$. This uses the independent Gaussian calibration.
The squared norm of the projection cannot exceed that of the
original vectors corrected by any common $c$.

Let $K_*$ be the resulting lower confidence bound on
$\sum\|u_t\|^2/12$. Two more comparisons use weights $w_t$
summing to zero over the cuts. For the transverse direction
integrate $f-BZ$, project on the 41 directions and centre in time.
For the gradient direction use the complementary projection of
accumulated $f$ and centre it. Conditional on the loops and
selection variables, the standard error of $\sum w_t\cdot Y_t$
is $\sqrt{3\sum\|w_t\|^2}$. Call its nonnegative lower limit $L$,
clipped to zero if the signal is unresolved. The squared bounds
below use the positive limit only.

## 2b · Which physical assumptions convert it to gravity?

For a region of comoving volume $V>0$, suppose the electric
contribution to its proper energy obeys

$$
\mathcal E_t \ge \mu K_t/a_t,\qquad \mu>0.
$$

For example, electric flux through fixed comoving faces is
invariant under conformal rescaling when the physical field
falls as $a^{-2}$. Its energy density falls as $a^{-4}$ and
the proper volume scales as $a^3$. A lower bound on the field
integral from the face signals requires a fixed reconstruction or
a volume-sensitive instrument. An arbitrarily thin layer carrying
the same face signal need not pay that energy. The conversion
$\mu$ includes an independent flux unit and spatial norm.

For the curvature comparison assume the [six-direction null
balance](../rest/APERTURE.md) with coupling $\kappa>0$ on that
region, nonnegative other null contributions, a Maxwell stress,
and a spatially flat homogeneous geometry. Write $\delta_t=-\dot H_t$
in proper time. The common null Ricci contraction is $2\delta_t$.
The six-direction mean of the Maxwell null stress is $4\rho/3$.
Integrating over the proper volume $a_t^3V$ then requires

$$
\kappa\mu K_t\le (3/2)V a_t^4\delta_t .
$$

These are assumptions on the effective observations. The two
inequalities give bounds on cut averages, with $p=\min p_t$,

$$
\frac{\overline{\mathcal E}}{\mu}\ge \frac{pK_*}{n},
\qquad \frac{V\overline{\delta}}{\kappa\mu}\ge
\frac{2p^4K_*}{3n}.
$$

The same left sides are bounded below by
$L^2/(12n\sum_t\|w_t\|^2/p_t)$ and
$L^2/(18n\sum_t\|w_t\|^2/p_t^4)$ respectively by weighted
Cauchy–Schwarz. Combine bounds by taking the larger one in
their simultaneous family. No independence between tests is needed.

| Receiver 0 | Admitted cuts | $K_*$ | Lower mean energy divided by $\mu$ | Lower mean $V\delta/(\kappa\mu)$ |
|---|---:|---:|---:|---:|
| L1-990073, full history | 104 | 181.92 | 0.01888 | $1.585\times10^{-8}$ |
| L1-910326, 15–127 | 111 | 150.77 | 0.01466 | $1.231\times10^{-8}$ |

These are the norm bounds, rounded down, with the [eleven-test
allowances](SOURCES.md). Equal weights over the selected cuts
give neither a proper-time integral nor a bound on the sign of
$H$. The older six-test intervals in [the first calculation](volume.json)
use a different error budget.

### Two cuts with the same occupations

On the [prepared histories](README.md) compare cuts 36 and 180.
Use the simultaneous lower and upper limits on uncorrected central
cost. A lower limit $D$ on the change in its square root bounds
$\|E_{180}-E_{36}\|/\sqrt{12}$ from below. The triangle inequality
allows any one common offset. For the two next chords $p,q$,
[the finite implication](Expansion.lean) gives

$$
\frac{\max\mathcal E}{\mu}\ge
\frac{D^2}{(1/\sqrt p+1/\sqrt q)^2},\qquad
\frac{V\max\delta}{\kappa\mu}\ge
\frac{2D^2}{3(1/p^2+1/q^2)^2}.
$$

The two chords are 0.0110343 on both rotating histories.
Forward gives 37.65 and $3.372\times10^{-5}$, backward 35.02
and $3.136\times10^{-5}$ as lower bounds. Return gives zero.
Waiting supplies no chord. In the [arbitrary-length construction](GROWTH.md)
a last rotating cut followed by another motion always has a
positive minimum chord in this fixed placement. The signal change
can grow linearly. The required peak proper energy then grows
at least quadratically even allowing dilution under these premises.

The [vacuum wave check](BALL.md) limits one proposed source of
the conversion. Independent distances, a flux-to-volume calibration
and a measured optical response or a theorem forcing that response
on the same records remain open.
