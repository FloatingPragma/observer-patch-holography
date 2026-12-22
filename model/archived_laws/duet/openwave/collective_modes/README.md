# Three receivers see one damped phase

22 December 2026 · Duet L0 · 1 and 2a · OW-03 and OW-30

**Early answers at 15 predict later answers at 16 and 0.** The
sign arrives at 6 from 0. It can next return to 0 or cancel at
either 15 or 16. In all three exit classes a linear combination of
successive readings obeys the same second-order recurrence. Its
angular step is .079292 for a double and .097359 for a vacancy per
ready mark at 6. Taken together, these two responses recover one
elementary clock step of .0625 radian.

[Calculation](triplet.py) · [All probabilities and held predictions](triplet.json)
· [One cancellation exit](../FIRST_RETURN.md) · [Clock calibration](../free_age/PRICE_CALIBRATION.md).
Run from the repository root. Append <code>--write</code> to refresh the receipt.

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.collective_modes.triplet
~~~

These are calculated probabilities under the unsteered lottery.
The inversion uses one receiver and no fitted timing or phase
parameter. Prediction at the other receivers additionally uses
their static detector and port calibrations. Survival to late ages
is rare and the numerical inverse is sensitive to sampling error.

## 1 · The launch and every way of leaving

Open sign $s$ at 0, opposite signs at 15 and 16, singles elsewhere.
Use $s=+1$ for a double and $-1$ for a vacancy. Give 0 and 6 reserve
3.5 and the others 3. All seams start blank. Give 0 the sharp ground
ray and all others the upper ray $e_4$. No sign starts with phase
coherence between scores.

Require the first jointly ready question touching either 0 or 6 to
be the moving 0→6 comparison. Require phase tag 4 at the new single
at 0 and sum all work labels. Keep every earlier refusal. Before
this question, settings elsewhere cannot move any sign or reserve
or mix scores on an upper hand. The two watched homes have sharp
inputs on which their earlier ready and wait filters are scalar.
The launch probability is therefore the proposal weight of the
required setting times its joint approval and tag probability, divided
by the summed approval weight of all settings touching 0 or 6.
It is .04691792 for each sign. All other starts are misses.

After launch the sign at 6 is a mixture of amplitudes on ground
and one excited direction. Count 6's **own ready marks** starting
on its next question through the first movement or cancellation.
A ready reply counts even if a partner waits. The opening uses both
spare halves. No face can pay on a single written seam. Checking
all 180 settings leaves exactly six active load settings at 6.

* A comparison on 0–6 holds the sign at 6 or returns it to 0.
* Each choice on 6–15 or 6–16 cancels the signs at those homes.

Until exit the three peers remain upper at price 3. At each mark a
particular active setting and ready partner has probability
$\eta=(13/165)d$, with $d$ the upper ready probability at 3.
Indeed the setting weight is $13/1200$, while all questions touching
6 have weight $11/80$. The local filter is independent of the
setting. The exit probability is $r=5\eta=.38464630$ per mark.
The three destinations occur in proportions 1, 2, 2. The probability
of a hold given survival of a mark is $\alpha=\eta/(1-r)=.12501633$.

On strict exit one opposite sign survives. On refund the blank ledger
and two spare halves return. From there the halves can be routed
back to 0 and 6, the sign can move again, and either strict exit
can follow. Other funded excursions can always be retraced. Each
move consumes both halves until refund or cancellation. Every
required answer has positive probability bounded below on this
finite budget, so a strict exit eventually occurs almost surely.
The net sign prevents an all-single ending. At a strict exit the
verifier checks stable faces, agreement on the remaining sign type
and delivery of the journals over the neighbour graph. No elapsed
time is assigned to that delivery.

## 2a · What each receiver scores

For an exit at age $n$ collect these conditional probabilities.

* At 15 keep the two load settings separate. For each, count
  phase 0 or 3 together as ground, and count phase 1 separately.
  Sum all noisy work outcomes. This gives four numbers.
* At 16 count phase 0 or 3 together. Both settings give this
  same reading, since port 1 preserves ground.
* On refund, 0 records a ready answer on its **next own question**
  at price 3.5. All settings and both readiness answers enter.

These are alternative exits on repeated preparations. Match 6's age
by the shared exit receipt. No common clock across homes is needed.
For a single setting multiply a conditional reading by
$.04691792\,\eta(1-r)^{n-1}$ to obtain the expected score per opening,
counting every miss as zero. Use twice that factor for 16 pooled.
The one-setting factor falls to $2.48\,10^{-6}$ at age 16
and $1.68\,10^{-13}$ at age 50. No experimental precision on such
records is claimed.

## Why there is a common recurrence

Let $U$ be the port-0 launch pulse on the triplet. It is the identity
plus a scalar times a rank-one projector. Ground and its image under
$U$ span an active two-dimensional space, invariant under the score
filters, the hold $U^\dagger$ and the refund turn $U$. Denote by
$D$ the channel summing every local wait until the next ready answer.
For the diagonal ready and wait amplitudes $R_i,W_i$ in the
[specification](../../SPEC.md), its entry multiplier is

$$
D_{ij}=R_i\overline{R_j}/(1-W_iW_j).
$$

This sum is valid because the active prices and the other hands'
upper scores cannot change before exit. It preserves populations.
Let $X_n$ describe the active hand just after the $n$th ready
filter and before that mark's turn, given survival up to the mark.
The age update is

$$
X_{n+1}=D\big[(1-\alpha)X_n+\alpha U^\dagger X_n U\big].
$$

The exit hazard is independent of the hand, including its previous
waits. Every receiver therefore reads a fixed linear functional of
this **same** $X_n$. A free refund turns the hand back to 0 before
the next ready test. At 15 and 16 the strict partner is upper.
The joint sign is scalar, the seam phase is scalar within the
triplet, and the phase labels after the turn give the stated
projections. The calculation sums the native terminal branches and
checks selected positive wait and hold words against the comparator.

The trace-one active space has three real varying coordinates.
Take a row $y_n$ consisting of 15's first three readings in the
order ground and 1 at setting 0, then ground at setting 1.
Form $d_n=y_{n+1}-y_n$. Stack $d_1,d_5,d_9$ in a matrix $L$
and $d_2,d_6,d_{10}$ in $R$. Then

$$
A=L^{-1}R,\qquad y_{n+1}=y_n A+(y_2-y_1 A).
$$

Only ages 1–3, 5–7 and 9–11 enter. Invertibility establishes that
these readings span all three varying coordinates on this launch.
The least singular values exceed .000026. Condition numbers are
882 and 496. These are floating calculations. Reusing rounded or
noisy input probabilities could change the inference materially.

Any other fixed detector on this active space is affine in $y_n$.
The verifier expresses its calibrated two-level effect in the
basis consisting of identity and the first three effects at 15.
The calibration uses port matrices and sharp next-ready rates
at 0. No age response at 0 or 16 enters the fit.

| Initial sign | Held age | 15, setting 1, phase 1 | 16, ground | 0, ready |
| --- | ---: | ---: | ---: | ---: |
| Double | 12 | .133377 | .911798 | .808027 |
| Double | 16 | .195501 | .851898 | .808385 |
| Double | 20 | .261664 | .775490 | .810287 |
| Vacancy | 12 | .071706 | .909979 | .808320 |
| Vacancy | 16 | .113696 | .850749 | .808754 |
| Vacancy | 20 | .177760 | .779102 | .810741 |

Before rounding the program checks all six predictions through
age 51 against direct propagation to $10^{-9}$. The receipt retains
all primary probabilities. Sensitive derived values are rounded
after checking.

### Transfer the detector map without using the port matrices

Learn an affine map from the first three readings to the last
three using the double alone. Use the same three early differences
at ages 1, 5 and 9 at all receivers to determine its slopes and
age 1 for the intercept. Apply that map to the vacancy recurrence
from 15's early answers alone. At age 16 it predicts .113696
for the fourth reading at 15 and .850749 for 16. Both agree through
age 51 within $10^{-9}$ before rounding. The active plane is the
same for either launch turn and the strict settings are unchanged.

On refund the turn reverses with the sign. The transferred map
predicts .818375 for 0 at age 16 against .808754, and its largest
miss exceeds .012. This negative control distinguishes a common
response from an assumption that every exit keeps its orientation.

**Correcting the refund needs no fitted reading at 0.** Let $G(y)$
be the ground probability at 16 calibrated from double ages
1, 2, 5, 6, 9 and 10. Let $F_s(y)$ be the affine age update at
15 for sign $s$. The ground probability after the refund turn is

$$
L_s(y)=\frac{G(F_{-s}(y))-(1-\alpha)G(y)}{\alpha}.
$$

Indeed, the hold for the opposite sign acts as this sign's return.
The wait sum preserves ground populations. Applying $G$ to the
opposite update thus mixes the unturned ground probability with
the one after the desired turn. For sharp ready probabilities
$p_0,p_1$ at price 3.5 the corrected forecast at 0 is
$p_1+(p_0-p_1)L_s(y)$. Both signs agree at every checked age to
$10^{-9}$, including .808754 for the age-16 vacancy. This uses
the turn reversal and common readout assumptions without numerical
port axes. The negative control alone used early refund readings.

### Recover the exit law from conditional readings

As a separate inverse test, withhold the exit counts and both
sharp ready rates. Fit three coefficients to the double's
conditional ready probabilities at 0 at ages 1, 5 and 9 only.
Use rows $[1,G(y),G(F_{-s}(y))-G(y)]$. The previous identity
gives $A=p_1$, $B=p_0-p_1$ and $C=B/\alpha$. Hence
$r=5B/(C+5B)$. The solve has condition number 264.3 and yields
$r=.38464630$. This predicts first-mark probabilities .07692926,
.15385852 and .15385852 for exits to 0, 15 and 16 respectively.
Multiply by $(1-r)^{n-1}$ for age $n$. It also predicts all the
vacancy refund readings to $10^{-9}$. The inversion requires the
known ratio of one hold setting to five exit settings with equal
partner admission. Changing those relative weights would require
an independent measurement of their ratio.

### Predicting the phase scale from the prices

With a unit score gap and exponential admission, the three fitted
coefficients above give two further readings. Use unrounded coefficients.

$$
\beta_{\rm price}=\log\frac{A}{A+B}=.0625,\qquad
Q=-\frac{\log(A+B)}{\beta_{\rm price}}=3.5 .
$$

The refund restores half a unit. Before refund, the two ready
probabilities at 6 are $g_0=(A+B)e^{\beta_{\rm price}/2}$ and
$g_1=A e^{\beta_{\rm price}/2}$. Summing the geometric series of
shared wait amplitudes predicts a coherence multiplier of magnitude
$\sqrt{g_0 g_1}/(1-\sqrt{(1-g_0)(1-g_1)})=.99660144$ per ready
mark. Below we check both the damping and the equality of the
phase step to the price slope using traces and determinants. The
two inversions share some early readings. They fit different
quantities and impose no equality in the fit. The law declares
the shared coefficient. This test checks its observable consequences.

## Isolating the shared oscillation

The roots of $A$ are a real $b$ and a conjugate pair $z,\bar z$.
For **any** of the six readings $P_n$ define

$$
Y_n=P_{n+2}-(1+b)P_{n+1}+bP_n .
$$

This removes the constant and the real root. Every remaining signal
satisfies $Y_{n+2}=2\Re(z)Y_{n+1}-|z|^2Y_n$. Both quadratures can
be recovered from two successive values once a common orientation
of $z$ has been chosen. Every channel has a nonzero coefficient.

| Initial sign | $b$ | $\lvert z\rvert$ | $\arg z$ per mark at 6 |
| --- | ---: | ---: | ---: |
| Double | .98923275 | .98721670 | .07929160 |
| Vacancy | .99281814 | .98543251 | .09735890 |

Omitting the survival normalization multiplies each root by $1-r$,
up to the separate constant launch and destination factors. Neither
reading supplies an undamped mode.

## Recovering the elementary clock independently

On the active Bloch coordinates let $d_c e^{i\omega}$ be the
ground-to-excited coherence multiplier of $D$. The two signs give
opposite holding rotations through $\tau=\pi/6$. The axis component
along the score direction is $u=2(2/5)-1$, from the calibrated
holding projector's ground expectation. Denote the measured traces
by $T_+,T_-$ and put

$$
a=1-\alpha(1-\cos\tau)(1-u^2),\qquad
c=2-\alpha(1-\cos\tau)(1+u^2).
$$

The fitted matrix is similar to the three-coordinate action of the
age update. The mixture of identity and rotation has axial entry
$a$, planar trace $c$, and planar antisymmetric part reversing with
the sign. Taking determinants and traces gives

$$
d_c^2=\frac{\det A}{1-2\alpha(1-\alpha)(1-\cos\tau)},\qquad
\cos\omega=\frac{(T_++T_-)/2-a}{d_c c},\qquad
\sin\omega=\frac{T_+-T_-}{-4d_c\alpha u\sin\tau}.
$$

Both determinants give $d_c=.99660144$. The two traces give
$\omega=.06250000$ modulo $2\pi$ with the supplied orientation.
This extraction uses the shared exit hazard, the holding turn and
the two early records at 15. The temporal phase parameter enters
the forward calculation of those records and is withheld from this
inverse. Reversing the reference conjugates the answer.

## Failures and limits

Keep the same exit ages and change only the internal response.
Erasing cross-score coherence at every mark gives rank one in the
difference matrix. Replacing the hold by identity gives rank two.
Dropping the readiness phase alone leaves rank three, but some
readings miss by over .22 for each sign. A visible oscillation
alone cannot identify the elementary clock.

The three receivers recover a common phase on a signed visit with
all intervening holds and waits. A two-level memory at 6 followed by
the three different local readouts reproduces the entire calculation.
The differences of detector phase therefore supply no independent
spatial wavelength. The conditional frequency changes with which
exits compete, as in the [earlier test](../FIRST_RETURN.md). A
calibrated momentum, a common proper time and a massive dispersion
law on the same free mode remain open.
