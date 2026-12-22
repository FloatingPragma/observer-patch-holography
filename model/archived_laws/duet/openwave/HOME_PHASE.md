# Two phase clocks between departure and return

**When home 0 waits and the traveller answers ready, the traveller's
phases indicate two ticks away. The clock left at home gives one tick
on its first branch.** The next exact solution for home is 18.0044
ticks. A flat inertial home with an ideal timelike traveller requires
at least two. Reversing which participant waits gives one tick away
and two at home on the first branch.

The [earlier comparison](TRIP_TICKS.md) used a common conversion of
ready and wait counts. Here both durations have a detector reading.
The test assumes the two clocks measure proper time in common units.
The home detector measures only one component of a phase, so a bound
on late returns matters.

[Calculation](home_phase.py) · [Joint probabilities](home_phase.json).
Run `python -B -m model.candidate_laws.duet.openwave.home_phase`
from the repository root. These are calculated probabilities on
selected histories of the unchanged lottery. No such sample is claimed.

## 1 · Launch both clocks

Use the [two-frequency opening](DUAL_CLOCK.md) on L0. A vacancy with
the usual opening hand starts at 0. Home 1 holds a single in $e_4$,
home 2 a double in $e_3$. All three reserves are 3.5. Match the first
load questions on 0–1 in the local records of both homes, allowing
no intervening questions there.

1. Both answer ready on two holds at 0 with choice 0, then on a
   departure with choice 1. The sign goes to 1 and each home pays
   half a unit. At 0 keep phase tag 0 on the new single. Sum the work
   answers. Given these actions, the tag has probability
   $\sin^2(\pi/12)/2=.03349365$. It prepares
   $(e_0+e_3)/\sqrt2$ at home.
2. Either return immediately or insert one choice-0 question with
   exactly one wait. A wait blocks the action. Both prices stay 3.
3. On choice 0 both answer ready. The sign returns to 0, the bill
   is refunded, and home 1 reads the single arriving from 0.
   Record its phase tag and sum all three work outcomes.

Use **just after departure through the refund** for both clocks.
Home 0's own clock starts at that departure tag. Its reading is
taken at 1 after the known refund turn and crossing. The traveller's
reading comes later, from the hand now at 0. The conversion assumes
both transfers correspond to shared events, with no unknown transit
time or additional phase at either transfer. Agreement on which
questions occurred alone cannot supply that identification.

| Extra question | Match through refund per opening | Tag 0 at 1 | Tag 3 | Tag 4 |
|---|---:|---:|---:|---:|
| None | $1.26110\,10^{-7}$ | .416644 | .547128 | .036228 |
| 0 waits | $5.59896\,10^{-10}$ | .449919 | .540717 | .009364 |
| 1 waits | $3.84286\,10^{-10}$ | .358852 | .602222 | .038926 |

The three tag probabilities condition on the match. Each specified
proposal has probability $13/250$ among proposals touching either
home. The calculation includes that factor and all required answers
in the yield. The order is the participants' own question order.

## 2a · Read the home clock at 1

Let $\alpha=\pi/12$, $\omega=(3+\sqrt5)/32$ and $\theta=5/18$.
The [separate calibration](RETURN_CALIBRATION.md) measures the upper
gap and link angle. Use the phase convention of that calibration. For
a proposed home duration $D$ the tag probabilities give

$$
 u=\frac{P(4)}{\sin^2\alpha},\qquad
 A=2\sqrt{u(1-u)}\cos\alpha\,\frac{2\sqrt{22}+2}{15},\qquad
 C=P(0)-P(3)=-A\sin(\theta-\alpha+\omega D).
$$

Here $u$ is the upper population after filtering. The refund turn
leaves $e_0$ alone and has upper diagonal entry
$e^{i\alpha}\cos\alpha$ on $e_3$. Its other upper component gives
tag 4. The single crosses from 0 to 1, shifting its upper phase by
$-\theta$. The odd analyser reads the imaginary part. Summing the
three noisy work filters multiplies the cross term by the sum of
their ground and upper amplitude products, $(2\sqrt{22}+2)/15$.

An independent check uses the measured ready probabilities $p,q$
for ground and upper at price 3. For $r$ ready and $w$ waiting
answers at 0 in the interval the odds $u/(1-u)$ equal
$(q/p)^r[(1-q)/(1-p)]^w$. Thus the change of visibility caused
by waiting is measured separately. Replacing departure tag 0 by 3
reverses the contrast and preserves the yield and tag 4 in every arm.

| Extra question | Measured $C$ | $C$ at $D=2$ using that arm's $u$ | First $D$ | Reflected $D$ |
|---|---:|---:|---:|---:|
| None | −.130484 | −.245812 | 1 | 18.0044 |
| 0 waits | −.090799 | −.171050 | 1 | 18.0044 |
| 1 waits | −.243369 | −.243369 | 2 | 17.0044 |

For a deterministic duration these columns give both solutions in
one period. With $d=\theta-\alpha$, the first is
$D_0=[\arcsin(-C/A)-d]/\omega$ and the second
$(\pi-2d)/\omega-D_0$. Add any whole period $2\pi/\omega=38.3994$
consistent with nonnegative time. The first branch ends at 9.5022.

## 2a · Read the traveller on every refund tag

Append the [five detector questions](DUAL_CLOCK.md#what-happens-next).
The double moves to 1, the final contact cancels the pair, and 1
reads phase given work label 1. Count every failed match as zero.
Per-opening rates include the probability of matching proposals at
each participating home from opening through its own last required
question. Divide this known factor out before inversion.

The [calibrated detector](DUAL_CLOCK.md#1--calibrate-and-check-the-measurement)
expects the spectator at 1 in $e_4$. This is true for refund tag 4.
For either other tag its ground and upper populations are equal. It
waits once, then answers ready $n=2$ times, or $n=3$ for optional
port 1, before exiting to 2. All its intervening turns preserve
score. With $p',q'$ the sharp ready probabilities at 3.5, its
contribution relative to tag 4 is

$$
 F=\frac12\left[1+
 \frac{(1-p')(p')^n}{(1-q')(q')^n}\right].
$$

Divide those joint rates by $F$ before inversion. This correction
uses the known spectator preparation. The four settings retain
their own success probabilities. For **each** refund tag the nine
calibrated rates recover a trace equal to the match probability
including that tag, with the proposal factors removed. Both
normalized coherence magnitudes are one. The other eleven rates per
tag are withheld. The calculation checks all 99 held rates within
relative tolerance $10^{-9}$.

For example, take refund tag 0, optional port 1, final choice 0
and final phase 0, index 5 in the receipt. The last column uses the
same recovered populations and switches the proposed trip duration
between one and two ticks.

| Extra question | Corrected lower and upper angles | Joint rate per opening, predicted and read | Other duration |
|---|---|---:|---:|
| None | −.250000, −.654508 | $2.06779\,10^{-18}$ | $1.81053\,10^{-18}$ |
| 0 waits | −.312500, −.818136 | $6.77412\,10^{-21}$ | $7.65932\,10^{-21}$ |
| 1 waits | −.250000, −.654508 | $2.42875\,10^{-21}$ | $1.93252\,10^{-21}$ |

The two holds, departure and refund contribute turn powers
$-1,-1,+1,+1$ on the traveller. They commute with the filters and
cancel. Subtract the opening phases and the traveller's upper link
shift $+\theta$. The two angles are $-T/16$ and $-\omega T$ modulo
whole turns. The [two-frequency implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63)
fixes $T$ at 4, 5 and 4 respectively for exact frequencies and
a common real elapsed time. This applies even to random times with
the [stated coherence and support hypotheses](DUAL_CLOCK.md#2b--which-elapsed-times-remain-possible).
Use additivity and **three calibrated ticks before and including
departure** to obtain trip durations $\tau=1,2,1$. The later
destructive detector contributes no ticks to this interval.

## 2b · A bound that allows a distribution of home durations

In a flat frame with inertial home and timelike traveller the
[return inequality](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_thread/seat_twin/Twin.lean#L22)
requires $D\ge\tau$. The arm where 0 waits requires $D\ge2$.
For $2\le D\le16$, $\sin(d+\omega D)$ is at least
$s=\sin(d+2\omega)$, by concavity and comparison of the endpoints.
Thus the predicted contrast is at most −.171050. The calculated
reading is −.090799.

Even allowing arbitrary late times, a distribution supported above
or at two must place at least
$(s+C/A)/(1+s)=.118135$ of its probability **above 16**. This uses
only the global lower bound −1 on the remaining sine values. It
requires the same calibrated amplitude $A$ on all histories in the
matched home sample. The sharp launch and fixed filters give that
property here. Random hidden attenuation or extra dephasing could
lower the contrast. The traveller is checked on every refund tag,
so its inference covers this sample given the common preparation,
calibrated suffix and absence of a dependence on later settings
or on earlier disjoint proposals omitted by the match.

In particular the home comparison requires only 0 and 1 through
refund. The extended records also keep 2 untouched from opening,
and for some settings they keep 4 or 6 untouched. Those restrictions
select different proposal histories. Disjoint questions cannot
alter the two local instruments in Duet. This justifies the
proposal correction for the law. A proposed hidden elapsed time
that depended on those earlier disjoint questions would need
separate evidence that the same time distribution is being read.

For a deterministic traveller the [finite error estimate](DUAL_CLOCK.md#finite-errors-and-late-returns)
allows .016 tick error if both total phase errors are at most .001
radian and the time offset lies within 6,400 ticks. With the three
earlier ticks fixed and $1.984\le D\le16$, the predicted home
contrast still lies below −.169 for the stated amplitude and gaps.
The calculated per-opening rates are far too small for an archive
measurement at this precision.

**Scope.** The ideal comoving clocks, common units, endpoint
identification and flat inertial interpretation are hypotheses.
The records do not supply a physical range or constrain late
recurrences without an additional assumption. The reversed wait
passes the necessary inequality on the first branch. The immediate
return would require zero reached distance on that branch.
A general claim about physical time, independent rest energy or
spatial dispersion would require [additional calibration](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427).
