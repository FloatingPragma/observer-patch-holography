# Which hand reaches each collision detector?

When a double meets a vacancy both become singles. Relay sends each
hand to the **opposite** endpoint. In the [prescribed route](PLAN.md)
the hand from 11 is read at 5, and the hand from 1 is read at 15.
Only the first of those detectors is scanned. Its measured phase
tests an integral of the same contact gains that move the loads.

[Acquisition](runs.py) · [Path ledger](phase_math.py) ·
[Phase reader](phase_test.py) · [Measured intervals](phase_test.json)

## 1 · Two uninterrupted paths

Use a complete L0 Relay delivery. The data are the two local contact
words, the order of visits at each home, the opening meter contrasts
and the recorded detector outcomes. Assume one double and one
vacancy survive the first write, with all other homes single. Extra
pairs may have met during that initial deposit. The following argument
also works from the opening of a single pair. The reference interval
is $\pi/(6\ln 3)$ per active origin write.

Give every incoming hand the name of its initial home until its first
read. At each contact trace the hand through the turn at its departing
home, then through the directed link exactly when the lower home has a
nonzero gain. Use the inverse link from higher to lower home. Continue
at the arriving home's **next** local contact. A hand can have several
moves within one write. Its free rotation occurs once, before that
write's contacts. Independent appointments have disjoint endpoints,
so swapping their order preserves the two paths.

* Against a single, a double or vacancy either stays put or swaps
  loads. In the latter case [Relay](../law.py) swaps the hands.
  Consequently the same hand stays with each traveling defect.
* At the end of any write before their meeting, both occupied
  positions are nonsingle. The [trigger](../../unison_thread/law.py)
  reads a changed home only when it ends single. A sign at a former
  position reads a different hand. Neither traveling hand has reset.
* At the double-vacancy contact the gain is a unit even though the
  total is even. Both hands cross. Afterwards all loads are singles
  and no further gain is possible. Keep all remaining turns at the
  two detectors in that write. Both homes have changed and both
  [read and reset](../../unison_weave/law.py). Consensus delivery
  comes later and adds no turn to these two readings.

This proves the chronology for the two tags conditional on the
recorded transfers. It does not predict the path or assign physical
proper duration to an active write.

## 2a · Phase from a stored cut

Compare a neutral preparation to another whose first gain differs
by $q w$, where $w_e=h(a)-h(b)$ on contact $e=(a,b)$ with $a<b$.
Here $h$ is the indicator of the selected side. Match initial links
and all subsequent gains. The [gradient identity](../belt/FLIP.md)
says that at the opening of write $k$ the link acquires the factor

$$
 \exp\!\left(Y q(k-1) w_e/3\right),\qquad
 Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2).
$$

The factor commutes with all port rotations, link transports and
[free turns](../../unison_spindle/law.py). To attribute a difference
to this factor, require the same initial hand, detector basis and
ordered product of all remaining operations along the compared
hand. Equal gains alone need not give equal turn products. In this
calibration every port turn is a full turn, the opening links are
identity, and the crossing sequence and subsequent gains are checked.

Let $X=D,V$ refer to the hands of the double and vacancy. Write
$h_X(k)$ for the indicator after write $k$, using the actual detector
at the meeting write $T$. For every hand crossing from $a$ to $b$
in either direction count $(k-1)[h(a)-h(b)]$. Include the last swap.
Summing successive differences within each write and then over writes
gives the integer

$$
 M_X=\sum_{k=2}^T (k-1)[h_X(k-1)-h_X(k)]
     =\sum_{k=1}^{T-1}h_X(k)-(T-1)h_X(T).
$$

The whole hand therefore acquires $\exp(Y q M_X/3)$. The phase of the
doublet **relative to the triplet** changes by

$$
 q\delta_X=-5qM_X/18\pmod{2\pi}.
$$

The coefficient follows from the two block weights and calibrated
drift. A change common to the whole hand has no effect on a detector.
The shifts need not be opposite on general paths.

## 2b · One transferred unit and two transported hands

Let $f_{k,e}$ be the gain of the lower home. The weighted current
and the last contact's contribution are

$$
 J=\sum_{k=1}^T(k-1) w^\top f_k,\qquad
 C=(T-1)w_{e_*}f_{T,e_*}.
$$

A vacancy moves along the signed gain, a double against it. At the
last contact both cross but only one unit is transferred. Therefore

$$
 J=M_V-M_D-C=\sum_{k=1}^{T-1}[h_V(k)-h_D(k)].
$$

For the second equality, the sum of loads minus one inside the cut
changes by $w^\top f_k$ per write. It equals $h_D(k)-h_V(k)$ before
the meeting and vanishes afterwards. Summation by parts gives the
same $J$. The [ledger](phase_math.py) checks both identities against
the two endpoint words without using a hand sign or simulator field.

Here 11, 10 and 15 are inside, and 1 and 5 outside. Both paths stay
on their original sides until contact 21 from 5 to 15 on write $T$.
The gain at 5 is $+1$. Thus $J=C=-(T-1)$, $M_D=T-1$ and
$M_V=-(T-1)$. The prediction for the hand read at 15 follows on the
same assumptions. Its phase has no separate threshold scan here.
The current is in load units. These equations supply neither
a species assignment nor a calibration of particle charge.

## Reading a phase without fitting a clock rate

Rotate the initial doublet at 11 by $\phi$. The whole product up
to the first read is block diagonal. Absorb the detector basis and
the neutral path into two complex numbers $a,b$. For the measured
positive-sign probability at 5,

$$
 P_q(\phi)=|a+b\exp(i\phi+iq\delta_D)|^2
   =c+2\operatorname{Re}(z\exp(i\phi+iq\delta_D)),
 \quad c=|a|^2+|b|^2,\quad z=\overline a b .
$$

First take only the brackets at $0$ and $\pi/2$. Put
$F_q=P_q(0)-iP_q(\pi/2)$, $D_\pm=F_{\pm1}-F_0$. Then

$$
 F_q=(1-i)c+2z e^{iq\delta_D},\qquad
 u=-D_+/D_-=e^{i\delta_D},\qquad
 (1-i)c=F_0+D_+/(1-u).
$$

This determines a relative phase modulo $2\pi$ without a clock rate
or visibility fit. The withheld probabilities at $\pi$ and $3\pi/2$
must be $2c-P_q(0)$ and $2c-P_q(\pi/2)$ respectively. The comparison
requires the same two projected amplitudes across preparations apart
from the prescribed phase factors. It fails if one projection
vanishes, the relative phase is zero modulo $2\pi$ or the modulation
is unresolved. Under full turns the projected triplet amplitude
contains $a_0+(1-a_0)\exp(-iT\pi/6)$, $a_0=(5-\sqrt5)/10$.
Its magnitude is at least $1/\sqrt5$. The doublet has unit magnitude
in the same normalization, so
$|D_\pm|\ge |\sin(5 M_D/36)|/\sqrt5$. The actual threshold brackets
test visibility directly.

The measurement uses repeated controlled detector uniforms. Each
threshold is bracketed by signs in twelve complete settlements. The
[reader](phase_test.py) propagates the dyadic intervals by complex
ball arithmetic at 128-bit precision. It tests the phase against
every integer $M$ from $1-T$ to $T-1$ and checks the predictions
against the two reserved settings. The enclosures concern this
calibrated instrument. An ordinary single binary sign cannot resolve
a continuous phase.

## What home 5's signs resolve

The [432 settled records](receipts.json) contain 36 threshold
brackets. The phase intervals below use the first 18 brackets only.
They are in radians for positive $q$ against neutral, rounded outwards.

| Meeting write | Phase interval at 5 | Prediction | Only compatible $M_D$ |
|---:|---:|---:|---:|
| 5 | [−1.11551, −1.10699] | −1.11111 | 4 |
| 6 | [−1.39139, −1.38499] | −1.38889 | 5 |
| 7 | [−1.66819, −1.66437] | −1.66667 | 6 |

All 18 reserved brackets overlap their forecast intervals.
The largest absolute difference of interval midpoints is below
0.000419 in probability. Overlap is a consistency test. It does
not establish a unique microscopic explanation. The
[controls](test_phase.py) reverse the measured polarity labels,
remove the contrast and mislabel a reserved phase. The inferred
angle reverses, becomes unresolved and fails the reserved comparison,
respectively.
