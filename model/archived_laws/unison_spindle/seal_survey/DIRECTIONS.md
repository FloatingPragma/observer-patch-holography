# How many inputs does the transported clock need?

**2a and 2b · Both receivers obtain the same test on each L3 sphere.**
The signs challenge a common linear reduction to two inputs in
both conventions. The physical role of the three inputs is open.

[Selection](ACTIVE_PLAN.md) · [L3 comparison](L3_PLAN.md) ·
[Moment test](PLANE_PLAN.md) · [Full probability test](DIRECTION_PLAN.md) ·
[Independent checks](audit.json) · [Repeat](REPLAY.md)

## A shared prediction

On each write from 2 through 24 or the active stop, read the
three appointments of home $i$. Require the entering pair at
each appointment to have equal loads. Let $x$ be the three
opening differences divided by $\sqrt{12}$, positive when the
home's own opening is higher. In this calculation the signs
belong to $x$. Group either by local appointment order or by
the three incident port labels in order 0, 1, 5.

Take the first later active sign of the hand present at $i$
after those appointments. Follow exchanges even within the
last write. Use the delivered change flags to locate the read.
Ignore the sign value until the forecast is complete. From the
last reset, propagate through the earlier settings to an entrance
vector $v$. Propagate the parity detector backward through the
later settings, free turns and exchanges to a row $b$. The plus
probability given those controls is

$$
 P(x)=|b\,U_3(x_3)U_2(x_2)U_1(x_1)v|^2,\qquad
 U_j(z)=I+(e^{iz}-1)P_j+(e^{-iz}-1)Q_j .
$$

The two projectors are fixed by the [port prescription](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
Products always follow appointment order. Port ordering permutes
the arguments. These vectors are computed from reports. Neither
reader loads the simulator hand. An independent [forward polynomial](../clock.py)
uses the change mask with every requested answer set to plus.
On the 36,313 L2 calibration signs the largest probability
discrepancy is below $2.7\times10^{-12}$.

An appointment affects both participants. Trace both to their
next sign. Keep a triple only when it reuses no selected angle,
reuses no target and contributes to no other selected target.
The [selection](active.py) prefers fewer other affected answers,
then later writes and lower addresses. Eligibility, swaps and
target addresses use transaction words and sign presence alone.
Each chosen difference can vary without changing the transactions
or subsequent links, since these contacts are equal and occur after
link initialization. The comparison retains other **settings**
and the routes. It does not condition on other hand answers,
digests of the settings or answers, the separate openings of a
selected pair or arbitrary additional reports that could reveal $x$.

Under the unpulsed law with ideal independent errors the selected
triples are therefore independent standard normals conditional
on this information. The two opening means cancel and the
difference is independent of the average. This argument assumes
the stated preparation and sampling rule. It does not assert
independence of individual bits produced by a seeded generator.

## Two different ways to hide information

In the [first test](larger.json) the reader keeps the signs of
all three inputs. Integrate over a missing magnitude with the
half-normal law. The degree in any one angle is at most two.
The five-node Fourier rule in [hands.py](hands.py) uses
$e^{-k^2/2}(1+i\,\mathrm{erfi}(k/\sqrt2))$ as the characteristic
function at frequency $k$. For three erased magnitudes propagate
the second moment successively. All ratios compare forecasts of
the actual sign with and without the missing setting. Apply
$10^{-8}+(1-2\cdot10^{-8})P$ before scoring to keep both
outcomes possible. Logs are natural.

| Sphere | Signs | Spindle omit 1 | Omit 2 | Omit 3 | Loom minimum |
|---|---:|---:|---:|---:|---:|
| L3-1804 | 880 | 36.04 | 22.15 | 20.59 | 22.12 |
| L3-2804 | 789 | 16.51 | 18.42 | 13.30 | 14.57 |
| L3-3804 | 846 | 23.07 | **6.84** | 22.87 | 15.74 |
| L3-41004 | 782 | 13.38 | 17.63 | 12.92 | 20.73 |

Every target was written at a different home from the preparation.
The threshold is $\log(160/0.01)=9.68$. L3-3804 is inconclusive
on its second magnitude. Loom also responds to the three settings.
These results alone give no preference between the free turns.

In the second test, hide a **signed** component. A competing
model can use all perpendicular projections and the allowed controls
to specify any joint law of the selected signs. The same unit
vector $n$ must be invisible at every triple in that sphere under
the chosen order. This includes all fixed two-row linear maps
followed by arbitrary processing. It gives the model no separate
copy of the input signs.

Let $p_i(x)$ be the smoothed forecast of the observed outcome.
For a standard normal $Z$ define

$$
 D_i(n)=\mathbb E_Z p_i(x_i+n(Z-n^\top x_i)),\qquad
 E(n)=\prod_i p_i(x_i)/D_i(n).
$$

Under the model with true blind direction $n$, condition on the
projections, controls and all selected answers. Each missing
component remains a fresh standard normal and the components are
independent. Thus $E(n)$ has mean one. The probability that the
**infimum** exceeds $1/\alpha$ is at most $\alpha$ by applying
Markov's inequality to the true direction. This also explains
the erasure test with a missing half-normal magnitude. The
argument requires no independence of the answers under the
competing law. A forecast that sees only the proposed projection
gets zero log score at its own blind direction.

The [first two moments](plane.py) give a weaker exploratory test.
For conditional mean $m$ and covariance $C$ of the triple given
the sign under the detector model, predict the hidden coordinate
with unit variance and mean $b=n^\top m$, optionally adding
$n^\top(C-I)(I-nn^\top)x$. Its log ratio is
$b\,n^\top x-b^2/2$. Bound the sum as a homogeneous sextic on
three charts, putting the largest absolute component at one and
using Bernstein subdivision. With the covariance correction the
[pooled lower bounds](plane.json) are 28.10 and 22.01 against
$\log(30/0.01)=8.01$. No individual sphere clears that test.

## Full probability across all directions

The [follow-up](direction.json) uses $E(n)$ itself. Allow four
histories and their pool under both orderings. The threshold
$\log(10/0.01)=6.908$ applies within this exploratory family.
These are repeated analyses of an existing release. The nominal
risks in each design do not give one confirmatory error rate over
the research programme.

| History | Appointment order, lower log score | Port order, lower log score | Fresh run, finer grid in both orders |
|---|---:|---:|---:|
| L3-1804 | 27.04 | 25.26 | 27.28 / 25.50 |
| L3-2804 | 17.44 | 15.15 | 17.69 / 15.38 |
| L3-3804 | 14.86 | 17.93 | 15.06 / 18.14 |
| L3-41004 | 12.24 | 7.63 | 12.42 / 7.81 |
| Pooled | 86.45 | 83.84 | — |

**Between grid points.** Expand $p_i(x)$ in frequencies
$k\in\{-2,\ldots,2\}^3$. Multiply each observed harmonic by
$\exp(-v^2/2-iuv)$, with $v=k^\top n$ and $u=x^\top n$,
to integrate out the missing coordinate. Use polar angles
$\theta,\phi$. Antipodal symmetry gives periods $\pi,2\pi$.
The [calculation](direction.py) uses 65 by 129 nodes, followed
by a [separate replay](replay.json) with 73 by 145 nodes.

Here is the truncation bound. Extend either angle by an imaginary
part of magnitude at most $s=0.64$ with the other angle real.
Real and imaginary parts of $n$ are orthogonal, of norms at most
$\cosh s,\sinh s$. The symmetric cross term in $\Im(uv)$ has
operator norm at most their product. Thus each integrated
function is bounded in that strip by

$$
 C_i=\sum_k |c_{ik}|\exp\left(
 \tfrac12 |k|^2\sinh^2s+|k|\,|x_i|\cosh s\sinh s\right).
$$

Shifting the Fourier integral gives a coefficient bound
$C_i e^{-rs|j|}$ at index $j$, with $r=2,1$ respectively.
Sum both tails including aliases. For $N$ odd this gives
$B(r,N)=4e^{-rs(N+1)/2}/(1-e^{-rs})$ times $C_i$.
The cardinal weights have Euclidean norm one, so interpolating
in the second variable amplifies the first error by at most
$\sqrt{N_\phi}$. Use the sum of these two errors plus $10^{-9}$
per integrated probability.

For each cell majorize $\log D_i$ by its tangent at the central
node value $b_i$. Expand the sum of interpolants divided by
$b_i$ through second order. Use absolute first derivatives
times the half widths, the positive part of the largest Hessian
eigenvalue times half the squared half diagonal, and the sum
of absolute Fourier coefficients weighted by frequency norm
cubed times the cubed half diagonal over six. Include the error
above divided by $b_i$. Subtract these costs from the central
log score and minimize. The intermediate bounds are analytic.
Floating point and the numerical padding are not interval certified.

**Independent checks.** [Direct products and 64-node normal
quadrature](audit.py) on all rows at three axial and two oblique
directions agree within $2\times10^{-15}$. A detector restricted
to each plane scores within $6\times10^{-14}$ of zero there.
Reversing all selected settings simultaneously in the **forecast**
and running the forward reader agrees with reversing each triple
in its separate calculation within $3\times10^{-13}$. No modified
setting is counted as an observation.

## What the calibrated response identifies

For one fixed history, let $P(x)$ collect the unsmoothed plus
probabilities for all selected contexts at a common input $x$.
This is a family of conditional predictions. The experiment
records one sign at each context's own input. The following
stronger statement about the model uses the specified interaction.

Write $P=Fh$ with $h$ the constant and 62 pairs of real sines
and cosines. [Multiply the three Laurent polynomials](audit.py)
for each amplitude and autocorrelate the coefficients. The result
agrees with the five-node transform in each argument. Let $B$
select the six unit harmonics and $L=BF^+$ with singular values
below $10^{-9}$ of the largest discarded. The [checks](audit.json)
give $\|LF-B\|_F<6\times10^{-15}$ and $\|L\|_2<1.15$ on all
eight cases. The Fourier ranks are 63 and 65 in the two orders.

Let $d$ be Euclidean distance with differences reduced to
$[-\pi,\pi]$ in each coordinate. The unit harmonics separate
two points by at least $2d/\pi$ by the chord inequality.
The Lipschitz constant of $h$ is at most
$K=(\sum_k |k|^2)^{1/2}$ over the 62 representatives.
For a coefficient error $\Delta F$ this gives

$$
 \|P(x)-P(y)\|\ \ge\
 \frac{2/\pi-K(\|LF-B\|_F+\|L\|_2\|\Delta F\|_F)}
 {\|L\|_2}\,d(x,y).
$$

Here the left side uses the perturbed predictions. Even allowing
$10^{-9}$ per real coefficient, the computed lower factor exceeds
0.55 in all eight cases. This tolerance is a sensitivity check.
The [finite inequality](Survey.lean) requires the stated gap.
The calibrated response thus distinguishes the three angles
modulo whole turns and has rank three everywhere. It cannot
factor smoothly through the same two coordinates across contexts,
by the chain rule. The measured rejection above covers only a
fixed linear projection. Context-specific compressions, changes
of apparatus and the identification of angles with positions
are separate questions.
