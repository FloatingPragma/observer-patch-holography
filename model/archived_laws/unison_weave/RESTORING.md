# Can the receivers detect a restoring force without the round chart?

**2a · The calculation rules out zero restoring gain on Weave level 2
and Arc levels 2, 3 and 4** in the instrument family below. Home 0 and
the last home compare their delivered rate and pin records. The bound
is a calculation on each law using its assumed noise covariance. No numerical area, radius, pin gain, hand frequency or step
enters the reader. The test allows an unknown common direction in
which the side forces cancel. Its symmetry and the noise model matter.
A further bound on how unevenly the corners contribute separates
modest gains from distant alternatives. Arc is the reference law.
Weave is a distinct candidate. The final law remains open.

The [drift test](PIN.md) asks how a rate changes a position.
Here the observers also ask whether the position changes the next
rate. They use the same unlaunched settlements. No particle is
inserted. A scalar restoring term alone gives no particle identity.

## Shared inputs and assumptions

Take all eight [Weave deliveries](manifest.json) and all twenty
[Arc deliveries](../unison/round_screen/spectra/identification/README.md).
The [reader](restoring.py) authenticates both receipts. Use only
active writes through settlement and take overlapping copies once.
The [output](restoring.json) binds the run, two receivers, manifest
and digest for each group. Each level of each law has its own gains
and its own four histories. No observations cross between laws.

Within a group suppose the two position readings at a boundary have
the same pin gain $m$, with the meter and recoil variances of the
[calibration](PIN.md). Keep a common drift $a$ and allow the two
half kicks together to change the rate by $-b$ times the intervening
pin signal. Leave $b$ free. Suppose all side forces including the
recoils cancel in some fixed unit direction $v$ on the corners. The
direction must be the same throughout these four histories. This
hypothesis concerns the instrument. A round spacetime does not follow.

Use only the [subdivision labels](../unison/round_screen/geometry.py)
obtained by counting contacts to the twelve degree-five corners.
Group corners with equal sorted labels. Let $B$ have the normalized
indicator of each group as one column. Assume $v=Bw$ with
$\|w\|=1$. At levels 0 through 4 there are 1, 2, 4, 10 and 30
columns. The first test permits even signed weights. The second
also asks for

$$
 (w^T u)^2\ge 1/2,\qquad u=B^T{\bf1}/\sqrt{N}
$$

for $N$ corners. Equivalently, the standard deviation of the entries
of $v$ is at most the absolute value of their mean. The [checks](test_weave_restoring.py)
compare these two assumptions separately with the declared apparatus.
The square roots of its corner areas are constant within each class
to numerical precision, and the ratio of standard deviation to mean
is below 0.069 on every tested level. These weights cancel every side
by subtraction in the [Arc comparison](../unison/round_screen/spectra/identification/RESTORING.md).
Weave changes the transfer impulse within the same difference map,
so cancellation also holds there. The bound of one is an explicit
architectural restriction. The receiver never reads those areas.

## What survives cancellation

At each boundary take the previous rate minus the next, and the mean
of the closing pin and the next opening pin. In each series apply
$B^T$ to the corner columns. For $T$ writes take the orthonormal sine
transform on the $T-1$ boundaries, using rows proportional to
$\sin(\pi jt/T)$. Call the transformed rate and pin matrices $Y,X$.
At the true $b,w$ the entry of $(Y-bX)w$ on row $j$ is centered
Gaussian with variance

$$
 d_j(b)=\frac{4\sin^2(\pi j/(2T))+b^2}{2s}+\frac{s m^2}{2}.
$$

The differenced rate error, averaged pin error and two fresh pin
recoils give the three terms. The sine rows diagonalize the difference
covariance. Condition on allocation, including the stop. In Weave
also fix the comparator contrasts and sign draws. The contrast is
independent of the opening mean and cancels the shared field. Even
the sign-dependent impulses drop out. These statements require the
declared independent noise streams and resets. The residuals at the
true parameters are independent across rows and preparations.
Conditioning on the whole measured $X$ would change this argument.

Use [the duplicate, projected drift and recoil statistics](pin.py)
to bound $s,a,|m|$. With $s_-,s_+$ and $m_+$ from this calculation,
replace $s$ by $s_-$ in the denominator and $s m^2$ by $s_+m_+^2$
in the last term. This is an upper bound on the variance whenever
the calibration intervals cover. Keep unresolved calibrations.

## Eliminate the unknown direction

For each group take two banks of rows. One keeps the first 16 sine
rows from each history or all if fewer. The other keeps every row.
Divide each residual by its standard deviation upper bound. With
$k$ rows and per-bank risk $\alpha$, two necessary inequalities
for retention are

1. The sum of squares is at most the $1-\alpha/2$ quantile of
   $\chi^2_k$.
2. Each square is at most the square of the $1-\alpha/(4k)$
   standard normal quantile.

At true parameters the exact pivots give a combined failure probability
at most $\alpha$ per bank. Using the upper bounds only weakens the
tests on the simultaneous calibration event. The calibration uses
three other pivots per group. With $\alpha=0.05/35$, a union bound
over seven groups gives at least 95% joint coverage for the full
comparison under the specified sampling model. This covers the two
banks together despite the reused rows. The sensitivity comparison
dropping the longest run has its own bound. The procedures were
developed on published data. These are exploratory results.

To check a whole interval in $b$, use the largest variance bound
on it for each row. Beyond $|b|=1$ work in $r=1/b$, multiplying
the residual by $r$ and the variance by $r^2$. Both numerator and
variance are then regular at $r=0$. On either scale the resulting
matrix multiplying $w$ has the form $M+tD$ with $-1\le t\le1$.
For any diagonal nonnegative weights $W$ its weighted Gram matrix
is bounded below by

$$
 M^T W M+t(M^T W D + D^T W M).
$$

The omitted term is positive semidefinite. Start with the identity
weights and the sum threshold. One may increase a single row weight
by $p\ge0$ and add $p$ times the individual threshold to the sum
threshold. Every passing direction must still obey this inequality.
The code tries the row with the largest absolute projection at the
least eigenvector of $M^TM$. For the spread restriction one may also
add a positive multiple of $I/2-uu^T$ to the lower matrix, whose
quadratic form only decreases on the allowed directions. These
choices may use the data because the original inequalities already
apply to all rows simultaneously.

Reject the interval only if a single such lower matrix exceeds its
threshold times the identity at **both** endpoints. Affinity gives
the interior. Bisect uncertain intervals and retain all undecided
pieces including infinite tails. Each retained piece is an outer
bound and need not contain a feasible parameter. The computation
uses floating point eigenvalues with a positive margin. The
[tests](test_weave_restoring.py) check dense sine projections,
interior witnesses, both signs, zero and unbounded search domains.

## Results

The table gives the intersection of the two outer bounds under
the spread restriction. Apply the [two-step matrix calculation](../unison/round_screen/spectra/identification/RESTORING.md)
$\omega=2\arcsin(\sqrt{ab}/2)$ on these positive ranges. Angles
are in radians per active write. Endpoints are rounded outwards.

| Instrument and level | Drift $a$ | Restoring $b$ | Inferred $\omega$ | Zero still excluded without longest run? |
| --- | --- | --- | --- | --- |
| Weave 2 | 0.06029–0.06325 | 0.04003–0.10938 | 0.04913–0.08320 | No |
| Arc 2 | 0.05611–0.07112 | 0.01171–0.12891 | 0.02564–0.09579 | No |
| Arc 3 | 0.02933–0.03221 | 0.01171–0.05567 | 0.01854–0.04235 | No |
| Arc 4 | 0.01521–0.01549 | 0.00878–0.02930 | 0.01156–0.02130 | Yes |

Without a spread bound zero remains excluded in all four full groups.
Distant alternatives survive. For instance Weave level 2 also retains
$[6.4,\infty)$ and Arc level 4 retains $(-\infty,-32]$ and
$[1.6,\infty)$. Arc level 0 lacks enough rows for the recoil comparison.
Both level 1 groups allow zero. The first 16 rows alone with free
direction leave all gains open at Arc levels 3 and 4. Using every row
alone with free direction leaves zero open at Arc level 2.

An initial Weave check based on a single large contrast in the first
16 rows lacked sensitivity. The joint test uses the energy across
rows and their common direction. Removing the 934-write settlement
still loses the Weave distinction. All four full groups admit the
programmed equal-gain response $a=b$. In these wider bounds the
Arc level 4 response turns more slowly than level 2, while levels 3
and 4 overlap. Weave and Arc at level 2 remain compatible. Neither
law here requires an extra term for a particle. An independent proper
clock and a species measurement remain open.

## Replay

Use the [Arc archive layout](../unison/round_screen/spectra/identification/README.md#replay).
The eight Weave directories accompany the code. Their manifest
SHA-256 is `f89c3996813c0d3283445af053bc11856ccbd0945da0d834d0077f4eb75dc678`.

~~~sh
python -B -m model.candidate_laws.unison_weave.restoring ROOT restoring.json
python -B -m pytest -q model/candidate_laws/unison_weave/test_weave_restoring.py
~~~
