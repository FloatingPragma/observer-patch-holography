# What information survives a reading?

**Question 1.** At a changed home the reference and the modified
Spindle sample the same two effects before writing a sign.
Let $v_j=(e_0+i^j e_3)/\sqrt2$ at a home of parity $j$, let
$P_+=v_jv_j^\dagger$ and $P_-=I-P_+$. On native Spindle and
Loom the hand starts again on $v_0$ after either sign.

## A limitation of both reference instruments

Write $r=v_0v_0^\dagger$. The unnormalized native output for
outcome $s$ on input $\rho$ is
$\mathrm{tr}(P_s\rho)r$. Every exchange changes a slot at both
ends. Every changed home reads after its last contact in the
report. In particular every hand that moved ends the report
with a sign. With the ordinary record fixed, the next contact
operations permute the hands and rotate each separately. Their
choices and consent do not use hand outcomes. By induction the
later signs on that route have the same conditional distribution
for any two input hands before this read, even conditional on
the sign. This concerns the hand alone. The observer retains
the sign and the ordinary record can remember the journey.

In the modified instrument the unnormalized output is
$P_s\rho P_s$. The [Collider change](retain.js) implements
this for a pure input. The negative branch retains the
component along $(e_0-i^j e_3)/\sqrt2$ and all three untouched
components, then normalizes. The positive branch keeps $v_j$
up to global phase. Outcomes of probability zero need no
conditional output. The same operation applies during delivery.
The protocol keeps the original sign, trigger, draw count,
journal size and appointment order.

Here is the conditional reason for this choice. Suppose the
branch has Kraus operators $K_a$ with $\sum K_a^\dagger K_a=P_s$
and fixes every state supported on $P_s$. Each $K_a$ kills the
kernel by positivity. On the range each $K_a u$ must lie on
the ray of $u$ since a positive sum giving a pure state has
that support. Applying linearity to $u+v$ for independent
vectors makes the scalar the same on the entire range.
Thus $K_a=c_aP_s$ with $\sum |c_a|^2=1$. This gives the
[sharp selection theorem](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430)
on this input. Mere repeatability would allow a fixed ray in
each range. The construction imposes preservation of certain
inputs. Deriving it and the effects from a common repair
operation remains open.

## 2a · What the next sign tests

[The reader](travel.py) moves a basis and a list of origins
through the reported contacts. The first opening contrasts
give the initial links. The first gains and loop gradient give
the links used next. No hidden hand or seed enters. After a
first negative on a travelling hand, let $u$ denote the
conditional four-dimensional ray in the first receiving frame.
Let $q$ be the next detector ray pulled back through the
second contacts and exchanges. In the five modes and with
the specified inclusion of $u$, the predicted plus probability
is $|q^\dagger T(h)u|^2$. The three amplitudes are the triplet
axis, the rest of the triplet and the doublet. Their phases
are $1$, $e^{-i\pi h/2}$ and $e^{-i\pi h(3+\sqrt5)/4}$.
Loom has only the last rotation at rate $\pi/2$.

The second free turn follows the first journey and precedes
the next contacts. The [count inversion](../../candidate_laws/unison_spindle/relative_orientation/transfer.py)
weights each reading by the derivative at $h=1/3$. It retains
a cell if the midpoint is within the two-sided allowance plus
a bound for half the cell and numerical error. For weighted
harmonic matrix $M$ and rates $\omega$ the derivative magnitude
is at most $\sum |M_{jk}||\omega_j-\omega_k|$. The first
turn, the two pulses and link action remain fixed. This is
a calibration of a specified instrument.

**Why two reports cannot establish proper time.** On the selected
paths write $K_s$ for the memory immediately after the first
sign. Every observed second amplitude uses the product
$T(h)K_s$ followed by its contact matrix. For any proposed
$h'$ replace $K_s$ by $T(h')^\dagger T(h)K_s$. The first
effect is unchanged and the product is identical for every
contact sequence in this comparison. The replacement can
violate preservation of certain inputs. Fixing the instrument
removes that freedom by assumption. A next test can require
one common operation across different numbers of intervening
turns, since this cancellation uses exactly one turn. Even
that test needs an independent timing standard to distinguish
elapsed time from a count of the instrument's own operations.

For the [internal comparison](channel.py) remove all sensitivity
to the phase between the two blocks. Project the derivative
weights of the triplet alone off the four columns in the
[additional plan](CHANNEL_PLAN.md). After projection the
remaining harmonic is constant plus a single real sinusoid
at the triplet frequency. Bound numerical leakage by twice
the sum of magnitudes of residual weighted complex columns.
This also covers a common complex multiplier of modulus at most
one per parity. Loom's triplet never turns, so this comparison
has no power there.

### Which replacements are excluded?

A fixed output density in class $g$ predicts
$\mathrm{tr}(\rho_g q_iq_i^\dagger)$ after absorbing the
fixed turn into $\rho_g$. Use the residual of the forecast
against the 25 real Hermitian coordinates of these effects
as weights $w_i$. Even with numerical error the maximum
weighted mean is bounded by the sum over classes of
$\lambda_{\max}(\sum_{i\in g} w_i q_iq_i^\dagger)$.

Allow a much larger family on the first negative. In one
parity class let $R_i=u_i u_i^\dagger$ in the four-dimensional
input and $E_i=q_iq_i^\dagger$ in the five-dimensional output.
For any measurement with effects $F_k$ followed by preparation
of states $\sigma_k$, including any fixed turn, put
$X=\sum_k F_k\otimes\sigma_k$. This is the input partial
transpose of the Choi matrix in the input-first convention.
It is positive and has output partial trace $I_4$. Thus

$$
\sum_i w_i p_i
\le \frac{\sum_i w_i}{5}
+4\lambda_{\max}\left(\sum_i w_i R_i\otimes(E_i-I_5/5)\right).
$$

Indeed $p_i=\mathrm{tr}[X(R_i\otimes E_i)]$, the subtracted
term uses the input marginal and $\mathrm{tr} X=4$. This bound
allows any number of measurement outcomes. Use a separate
matrix for each parity. To choose weights, approximate the
closest vector of centered forecasts over positive trace-four
matrices by 160 projected gradient steps with momentum. Take
the residual against the retained forecast. The displayed
inequality is evaluated afresh for those weights and does
not require convergence. The [tests](test_channel.py)
independently assemble the product matrices.

All weights depend only on settings and earlier outcomes.
Conditional on these records, each terminal reading uses
one distinct hand and a fresh draw. For fixed conditional
probabilities the two-sided allowance for a weighted sum is
$\sqrt{\log(2000)\sum w_i^2/2}$ at error 0.001. Numerical
bounds use a further $10^{-7}$ allowance in the matrix tests.
Likewise, a log likelihood advantage of $\log 1000$ has
probability at most 0.001 under that specified alternative,
by the unit expectation of its likelihood ratio. These are
per-comparison errors. The same trials enter several questions.
The tests assume the law's draw model. They do not exclude an
apparatus that consults other reports, stores a classical copy
of a ray or uses a different operation on every preparation.

## 2b · A forecast without later settings

The [earlier forecast](ahead.py) uses a centre whose three
partners each visit that centre first. Only the loads and hands
of these four homes enter the centre's second report. Select
disjoint sets in address order from the booked slots. Neither
the membership nor the prediction uses a later comparator.

Conditional on report one, the common offset of the two new
meters cancels. Their scaled difference is a standard Gaussian.
Use the orientation of the centre at each contact. For all
eight sign words apply the integer load rule. An odd total
with a changed load exchanges the hands. The last exchange
identifies the incoming partner. In its absence the centre
keeps its own hand, including when an even total changes its
load. Exclude no-read outcomes from the sign counts and keep
their probability in the complement.

For each word, pull the final effect back through the pulses
after that exchange and the incoming link and pulse. If a
pulse phase has fixed sign $s$, the multiplier for an eigenvalue
difference $x$ is
$e^{-x^2/2}(1+i s\,\mathrm{erfi}(x/\sqrt2))$. This follows by
integrating $e^{i s x t}$ against twice the Gaussian density
on $t>0$. Reverse the sign for the adjoint. Average over the
eight words. This yields a joint forecast for each qualifying
source and the terminal plus sign. The [quadrature check](test_readings.py)
runs densities forward and integrates the pulses numerically.

Scoring reveals either no qualifying reading or the source
and sign determined by the later reports. All compared
instruments forecast the same routing and trigger probabilities.
Their joint likelihood ratio therefore reduces to the sign
ratio for the source that arrived. No later pulse magnitude
is needed. Disjoint sets use independent new contacts and
draws given the first report. Homes 0 and 319 receive the
same underlying observations. This agreement supplies one
sample per reading.
