# Three ready-count moments predict a held refund response

**2a · Independent calibration of the material clock.** On the two
stable-face preparations of [PHASE_LAPSE](PHASE_LAPSE.md), the first
three all-ready probabilities identify the traveller's two distinct
rates and their weights. They predict the fourth probability and
mixed ready/wait words. Combine this calibration with the separate
phase magnitude from [MOVING_DIAL](MOVING_DIAL.md) to predict the
later refund probabilities. Neither the initial ground weight nor
its sharp rate is supplied to the moment solve.

[Executable](face_moments.py) · [Receipt](face_moments.json).
Run `python -B -m model.candidate_laws.duet.openwave.face_moments`
from the repository root. The code verifies both earlier receipts,
computes new native word probabilities and compares the held
refund forecasts. These are finite detector probabilities, not
estimates from a new sampled history.

## 1 · What the two observers record

Use the same tagged 0→6 launch, with the opposite sign at 13 and
post-launch reserves 3 or 3.5 at both homes. Follow both signs of
this preparation. Home 6 receives the ground input after the
native mixing turn. Home 0 receives phase tag 4. Require the next
k touching questions to be faces containing both homes. The
record includes a failure whenever a specified question is absent
or the required answer fails. Conditional on the address match,
count the probability $A_k$ of all k answers at 6 being ready.
Sum every other participant's answers. Keep $A_0=1$. The matched
face probability, given a question touching either home, is $1/5$.
The receipt retains the corresponding full yield per opening.

The native stable-face operations cannot change the price, load or
edge ledger. Every outcome applies diagonal readiness filters,
and observers 0 and 6 share all these questions on their own
records. The checker verifies the complete first-face answer
instrument in the existing preparation. The other participants'
answers can be summed at every later stable question. The home-0
ready fraction $d$ on the first question is a separate measurement
used below. No mean clock rate or global time is assigned to the
proposal sequence.

On the occupied two-score preparation the native filters imply

$$A_k=a p^k+(1-a)q^k.$$

Here $p<q$ are the unknown lower and higher readiness rates and $a$
is the unknown lower weight. Given $A_1,A_2,A_3$ and the nonzero
variance $v=A_2-A_1^2$, solve

$$s=p+q=\frac{A_3-A_1A_2}{v},\quad
 t=pq=sA_1-A_2,$$

$$p,q=\frac{s\mp\sqrt{s^2-4t}}2,\qquad
 a=\frac{q-A_1}{q-p}.$$

The fit uses only those three measured probabilities and the
normalized count $A_0$. A supplied interpretation in terms of two
occupied scores is the premise of the solve. Reconstructing the
physical energy scale is a separate question.

| Price | $A_1$ | $A_2$ | $A_3$ | Inferred p | Inferred q |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | .8324675141 | .6931741829 | .5773394070 | .8290291182 | .8824969026 |
| 3.5 | .8068551813 | .6511768822 | .5256735121 | .8035225737 | .8553453273 |

The inferred lower population is .9356921938 in all four panels.
These values are recovered from the answer probabilities. The
normalized moments $A_2/A_1^2=1.00024822555$ and
$A_3/A_1^3=1.00075856918$ agree across the two prices. The whole
inferred rate distribution acquires the same real factor as home 0.

The independent fourth check uses $A_4=s A_3-t A_2$ and the native
four-question answer. It gives .4809943521 and .4244760259
respectively. More generally, a particular sequence of r ready
and w wait answers has probability

$$a p^r(1-p)^w+(1-a)q^r(1-q)^w.$$

The code evaluates each of the sixteen four-answer words and the
seven-answer word WRRWWRR against the native detector. For the
latter the two held probabilities are .002272192641 and
.003062633993. The receipt records every word prediction. The
comparisons keep the order in the actual word. Diagonal filters
make the predicted result independent of that order. No phase is
fitted to these word probabilities.

## 2 · Use a phase step from another preparation

Read the inferred step magnitude from the existing MOVING_DIAL
receipt, which uses a distinct 0→1→2 clock comparison. It gives
$\delta=.0625$ radians per ready mark, at the different preparation's
price of 18.5. The phase-lapse prediction transfers that value to
the two stable-face prices. The moment solve alone makes no such
phase prediction. The independent refund comparison tests that
transfer of calibration.

On every matched face question, sum both answers at the traveller.
Its excited-to-ground coherence acquires the multiplier

$$z=\sqrt{1-s+t}+\sqrt t\,e^{-i\delta}.$$

For the specified launch from sharp ground, the turn prepares a
pure triplet in its ground and one excited direction. The final
hold uses its inverse. This known preparation and return operation
fix the coherence visibility and orientation from the now
independently measured populations. Let $b=1-a$. The predicted
joint success of the hold and subsequent refund after n shared
face questions, conditional on those settings, is

$$H_n=d^2\left[q(ap+bq)+(p-q)\big(a^2p+b^2q+
 2ab\sqrt{pq}\,\Re(e^{-i\delta}z^n)\big)\right].$$

The code uses the three all-ready moments, the independent home-0
rate and the MOVING_DIAL phase magnitude to compute this entire
sequence *before* consulting the prior refund values. It includes
face waits by the multiplier z. The sign of the step cancels in
the real readout. The earlier PHASE_LAPSE receipt then provides
all seven held values, including n=0 and n=6. The largest absolute
prediction error across four panels is below $10^{-12}$, and the
per-opening joint yields agree, retaining the launch and setting
probabilities. For a positive sign, the sixth question gives a
visible contrast with the zero-phase prediction in both panels.

| Price | Predicted phase per face | Held refund, n=6 | Prediction with phase zero |
| --- | ---: | ---: | ---: |
| 3 | .05361902323 | .65843929390 | .65805656139 |
| 3.5 | .05194194837 | .58104106543 | .58071828052 |

The ratio of the inferred face phase magnitudes is .9687223907
and the real rate ratio is .9692332345. They differ by the earlier
PHASE_LAPSE amount, now predicted without supplying either sharp
rate or the opening ground population. The native ready/wait
statistics alone allow the phase-zero formula, because changing
only the relative ready phase leaves every diagonal word probability
identical. Its refund forecasts differ from the held values.

A nonselective preparation that erases the incoming coherence
between ground and the score-one direction gives another control.
The component preparations are legal native rays, mixed with the
inferred weights. They give the same all-ready moments and predict
a constant refund response .66321256125 or .58528303106. The code
checks both n=0 and n=6 using those separate native preparations.
Thus the population calibration and a phase step still require the
identified coherent launch and return reference. An upper-only
preparation gives zero variance and the two-rate inversion is
undetermined.

## 3 · Can a third occupied rate hide in three moments?

Yes, if the rate distribution is unrestricted. A .001 weight at
the separately measured upper rate d leaves adjusted moments
$(A_k-.001d^k)/.999$. Invert their first three members by the same
two-rate solve. At the two prices the resulting alternatives have

| Price | Alternative rates | Weights |
| --- | --- | --- |
| 3 | .82830793, .87003536, .97640983 | .90286463, .09613537, .001 |
| 3.5 | .80282357, .84326718, .94636886 | .90286463, .09613537, .001 |

They have identical moments through degree three, but their fourth
moments exceed the native values by $2.18054\times10^{-7}$ and
$1.92432\times10^{-7}$. Each has strictly positive three-atom
Hankel determinant. These are alternative effective rate
populations, not additional native rate settings. The genuine
Duet preparation at the same price has its two T rates and the
native D rate d. With .001 D contamination, adjust the two T
weights to reproduce the first moment. A native comparison then
gives a second-moment excess of .00001384095 or .00001300237,
exactly $.001(d-p)(d-q)$. A positive D weight at these same three
rates cannot reproduce even the first two moments together.

The held fourth moment also gives an exact support test without
supplying native rates. For any positive rate distribution $X$
consistent with the first three moments,

$$E[(X^2-sX+t)^2]
=A_4-2sA_3+(s^2+2t)A_2-2stA_1+t^2A_0.$$

The native held fourth makes this zero. Exact equality forces
support on the two inferred roots, since the squared residual is
nonnegative everywhere and vanishes only there. Every positive
third weight at a distinct rate makes it strictly positive. This
proof is a statement about exact word probabilities. Tiny weights
and nearby rates can evade a finite-precision instrument, and the
unrestricted third-rate example already requires resolving a
held probability difference of order $10^{-7}$.

**OW-03, OW-21 and OW-27.** The real filtering response can be
calibrated on the same two clocks before the phase-sensitive
refund. The held response supports the native local filtering
account of different clock ratios. These are computed finite
premises, with an independently identified phase step and a pure
matched launch. Neither a common proper time, a gravitational
source, nor a rest-energy calibration follows. The three rate
moments by themselves cannot make a phase clock.
