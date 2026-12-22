# The same journey and clock totals can give opposite interference

Ask 0 and 1 the same questions before and after **22 paid round
trips**. Keep both observers' tick totals in each window and the
total number of joint approvals. Count how many of those approvals
came before departure. The phase contrast at 1 traces a circle
as this count changes. Three conditional readings predict ten
others, including a reversal after six and a return after twelve.

These are probabilities computed from the [Duet instrument](../../quantum/instrument.py).
The long-window records are rare. The shorter test below shows
the effect at a higher rate. [Checker](coincidence.py)

## 2a · One pair of short windows

Use the [moving preparation and terminal detector](RETRACES.md).
Give home 1 reserve **13.5** to make both replies common on that
hand. The other prices are unchanged. The vacancy is at 0,
the double at 2 and the seams are blank. Outside 0 every hand
starts on $e_3$. At 0 use the two supplied preparations in
[the phase test](INTERFERENCE.md). Repeat the following experiment
on each. The sequence of opportunities is supplied.

1. Offer the 0–1 load comparison twice at setting 0. Stop at
   two questions, regardless of the replies. Keep one ready
   reply from each home.
2. Travel the fixed string **5505500005005055550000**. A 5
   means 0→4→0 and a 0 means 0→6→0. Each leg repeats through
   approval. All refusals, work and landing tags are included.
3. Repeat the first window. Keep one joint approval across
   the two windows together. It leaves both loads in place.
4. Move the double 2→1, then cancel 0–1. Read all work and phase
   answers. On the final phase tag at 1 score +1 for 0, −1 for
   3 and zero otherwise. The mean for input phase $i$ gives the
   real component of $Z$, the mean for input phase 1 its imaginary
   component. The means condition on the specified window records.

| Window with the joint reply | Probability per supplied run | $Z$ |
|---|---:|---:|
| Later | .00305419 | −.029384 + .061486i |
| Earlier | .00305419 | −.056184 + .038580i |

The two contrasts differ in phase by .5232655 radians. Two
readings alone cannot identify the circle or its step.

## 2b · The controlled clock comparison

A ready answer is a tick for that home. Both homes see one tick
in each short window, and the same two contacts and prices. One
window has a joint ready and a joint wait. The other has one
ready from each home on different questions. Reversing which
window has the coincidence changes the outcome. The double's
approach leaves it at 1 with price 3 as before. The expected
answer at the final detector includes every approach history.

This fixes the route and the tick totals **within the windows**.
During the trips the numbers of retries and the resulting elapsed
ticks are summed over. No equality of whole histories or of
proper durations is assumed. The experiment rules out a prediction
from the route and those totals alone. A local turn at each joint
approval explains the change. This does not measure a spatial
rotation or a free rest frequency.

## 1 · Why the same comparison predicts a circle

Give each window $N=96$ offers and keep $K=84$ ticks at 0 and
$L=48$ at 1. Keep 84 joint ready replies across both windows.
Let $j$ count the first window's joint replies, so the second has
$84-j$. All $j=36,\ldots,48$ are possible. In a window the counts
for both ready, only 0 ready, only 1 ready and neither ready are

$$
 (j,K-j,L-j,N-K-L+j).
$$

Let $R,W$ be the ready and wait matrices on the travelling hand
at 0, $U$ its negative turn about port 1 and $p$ the upper ready
probability at 1. The peer remains upper throughout both windows.
All factors commute on that contact. The instrument on 0 for a
single ordered record, up to a scalar phase, is

$$
 p^{L/2}(1-p)^{(N-L)/2} U^j R^K W^{N-K}.
$$

Sum probabilities over $\binom NK\binom Kj\binom{N-K}{L-j}$
such records. The checker recovers the four single-offer maps
from the native pair operators with the peer traced out. It
carries the three local tag registers on the trips, including
their [memory of earlier visits](RETRACES.md). No trip touches 1.

The ground reference is an eigenline of $U$ on input and in the
final interference row. Its turn phase depends only on the total
84. The doublet input is on the line with eigenvalue
$\zeta=\exp(i\pi/6)$. The journey can return that component or
send it to the orthogonal line with eigenvalue one. The first
component carries $\zeta^{84}$ and the second $\zeta^j$. These
are the only two terms in the interference. The unobserved norm
has no dependence on $j$ after the combinatorial factors are
removed. The input starts on two eigenlines in different
preserved blocks, and the final window's filters commute with
its unitary. Thus the conditional contrast has the form

$$
 Z_j=C+D\zeta^j.
$$

The pulse size enters the microscopic law. The existence and
visibility of the second term require the intervening transport.
With the journey omitted the contrast is constant, of magnitude
.161929.

### Withholding ten answers

Infer the step $s=(Z_{38}-Z_{37})/(Z_{37}-Z_{36})$ and centre
$C=(Z_{37}-s Z_{36})/(1-s)$ from just those three calculated
answers. Predict the rest as $C+(Z_{36}-C)s^{j-36}$. The inferred
step has angle .523598776 radians, the centre is about
$.000007062+.000000482i$ and the radius .01034692. A separate
four-question test with two ticks per observer and two joint
approvals in total gives the same step.

| $j$ | $Z_j$ | Probability per supplied run |
|---:|---:|---:|
| 36 | .01035309 − .00013555i | $6.05\,10^{-14}$ |
| 37 | .00903500 + .00505569i | $1.47\,10^{-11}$ |
| 38 | .00529788 + .00889239i | $6.78\,10^{-10}$ |
| 42 | −.01033897 + .00013651i | $2.83\,10^{-7}$ |
| 48 | .01035309 − .00013555i | $6.05\,10^{-14}$ |

The program prints all 13 readings and compares all ten predictions
to absolute tolerance $2\,10^{-11}$. This is a numerical check
against the same instrument. No sample of these rare windows
is claimed. The reversal is about the measured centre. It does
not give an exact minus on the full hand.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.coincidence
~~~
