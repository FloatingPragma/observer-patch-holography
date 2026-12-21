# A lower bound for the response at 7 under free offers

22 December 2026 · 1 and 2a · Duet L0

**After release, an observer can distinguish the opposite sign by a
stable first face approval or a later refusal to move.** On the opposite
preparations, observer 7 saw 41 stable first approvals and 26 such
refusals in 192 trials. These events are impossible on the 192 like
and 192 blank controls. The later event requires the first one.

[Receipt](free_check.json) · [Independent reader](free_check.py) ·
[Archive](free.json.gz) · [Setup](free.py).
Run `python3 -B free_check.py` here. The reader checks the uncompressed
archive hash, reconstructs the local tapes in reverse file order,
recounts ticks and prices, and recovers the preparation signs from the
paid choices. The calculation does not import the simulator. The
archive does not independently verify settlement or the random draws.

## Preparation and detector

All reserves start at the floor of six half units except at 2, 1,
3, 4, 7 with seven and 8 with nine. In the writing arms move the signed
excess $s$ from 2 to 1 then cancel at 0. In a blank omit that pair.
Approve face 0, then carry a signed excess $t$ from 8 to 3, 4 and 7.
Count time on 7 from arrival. The last carried price at 7 is six.
The 7→17 contact is blank. Release the proposals. No preference among
subsequent settings enters the scores. Count a stable first approved
face 10 before departure. Separately count an approved moving setting
from 7 to 17 refused at the reserve floor after that first approval and
before any sign move. The two hit windows sum to 246 and 350 ticks at 7
respectively. Earlier departures count zero.

For $t=+1$, the initial readings on 4–7, 7–16 and 7–17 are $(-1,0,0)$.
The only initially unstable faces are 10 in all arms and 0 when
$s=-1$. Either release pays one unit and leaves every face stable.
After a face 10 release the three readings are $(0,0,1)$. Moving
7→17 would now return a half to each carrier and cannot be refused.
After a face 0 release the three remain $(-1,0,0)$. Face 10 is then
stable and moving 7→17 requires an available half at both ends. Reverse
the signs to negate every signed reading. These statements follow by
enumerating the faces from the delivered graph. Observer 7 sees the
answer on face 10 and has no local record of face 0. Common observer 4 matches release
there to the later first approval on face 10 by its own local version.

## Conditional proposal bounds

To prove a positive rate it suffices to retain a subset of histories.
For this proof alone stop the successful subset on the first reserve
payment into 7. That leaves 7 at its floor through the three contests
below. No terminal approval on face 10 in the successful subset pays 7.
The initial unstable face 0 excludes 7. Before any departure or face
10 release, only a reversal 7→4 can move the sign in this subset.
Both 7→16 and 7→17 would require a spare half at 7.

At home $i$ with $h_i$ spare halves, readiness lies between
$l e^{-h_i/32}$ and $p e^{-h_i/32}$ with $l=e^{-3/16}$ and
$p=e^{(\gamma-3)/16}$. For 7 and 17 it takes the upper value
throughout the contests. The travelling upper hand was read only at
the single left behind. Home 17 has not received a sign. The quiet
turn and the readiness filters preserve the upper block. On this
prefix, the lower bound for a joint approval multiplies the individual
bounds. Hand readings use separate local filters before the joint
action. The total spare halves are two before a release and four
after face 0 pays.

An upper bound on the departure probability per proposal is
$d=0.65p^2/60$. The probability of an incoming reserve payment at 7
is at most $r=3p^2/600$. Each particular face is proposed with
probability $1/48$. Let

$$
a=e^{-1}/48,\qquad b=p^2l^3 e^{-2/16}/48,\qquad
c=0.65p^2e^{-2/16}/60.
$$

1. Get approval at 0 before face 10, departure or incoming payment.
   Here 0 denotes the face. Its rate is at least $a$, using all five
   lower levels and the two spare halves.
2. Get approval at face 10 before departure or incoming payment. Its
   rate is at least $b$, using 7 and 17 in the upper block.
3. Get approval for the 7→17 moving setting before departure or
   incoming payment. Its rate is at least $c$. In this subset that
   move must be refused.

At every prefix the success hazard exceeds a positive lower bound
and the competing hazard has an upper bound. Conditional on the next
proposal deciding the contest, the success probability is at least
the lower bound divided by the lower bound plus the competing upper
bound. The contest ends almost surely. Summing over possible deciding
proposals therefore gives the same bound without assuming constant
rates. This proves

$$
\Pr(\text{stable first approval})\ \ge\
\frac{a}{a+p^5/48+d+r}\frac{b}{b+d+r}>.073983,
$$

$$
\Pr(\text{later refusal})\ \ge\
\frac{a}{a+p^5/48+d+r}\frac{b}{b+d+r}\frac{c}{c+d+r}>.027853.
$$

The verifier brackets the square root by integer squaring and uses
alternating rational exponential bounds through degrees 19 and 20.
For 192 independent repetitions the respective chances of seeing
no successes are at most $3.9\times10^{-7}$ and .004411.
The actual reader retains the histories with incoming payments.
Forty of 41 first hits and all 26 second hits had no prior incoming
reserve at 7.

The observation uses delivered evidence of a sign-dependent payment
interaction after a prepared launch. Face 0 includes the writer homes.
This comparison supplies no independently calibrated physical
separation, propagation speed or electric strength.

## 2b · What can 4 and 7 date together?

The [local reader](receivers.py) uses only offers involving 7 from
arrival to the first qualifying refusal or departure. It has neither
the initial pair label nor a face 0 record. The probe sign is available
from the paid direction 4→7. A stable first answer predicts exactly
one earlier payment by face 0 since that arrival. Observer 4 shares
both bounding events with 7 and can check the intervening payment on
its own clock. In all 41 cases [the reconstruction](bracket.py)
finds the payment strictly between the two marks. The independent
reader also checks the converse on every completed first approval.
This fixes an order even when the observer at 7 never receives a
direct payment from the writer.

The [tick spans](bracket.json) rule out one constant conversion to
within half a tick. Let $a,b$ be the ticks counted by 4 and 7
between the shared events, and $z>0$ the number of 4's ticks per
tick of 7. Permit an arbitrary offset per history. With independent
timestamp errors bounded by $\epsilon$ in each local unit the
necessary and sufficient condition for the two shared marks is

$$
|a-zb|\le 2\epsilon(1+z).
$$

Both ends of each interval can use the error allowance in opposite
directions. Archive indices 121 and 155 (zero based) have the same
sign preparation. Observer 4 counts 2 then 31, or 2 then 2, on the
two sides of the payment. Observer 7 counts 21 or 9 overall. The
bounds from $(33,21)$ and $(4,9)$ alone meet at $z=37/30$ and
$\epsilon=213/134$. Moving the rate in either direction worsens
one bound. The verifier checks this optimum on all 41 matched spans.
This permits fluctuations in admission, stochastic clock conversions
and many geometries. The result is about the two recorded marks. A
common physical duration or source of curvature remains to be derived.

## Reproduction and interpretation

Use the [replay commands](README.md#the-direct-readings). The generator
uses initial hand 4 at all homes and independent seeds
`[202612220010, s+1, t+1, i]` for `i` from 0 through 95, both signs of
$t$ and $s=0,\pm1$. It completes face settlement and delivery to all
20 homes after stopping the observation. The [counts](receivers.json)
include preparation and completion, 63,397 offers with 5,992 waits and
187,797 ready marks. The observed fractions are frequencies on those
seeds. The probability bounds above come from the rule.

This probe itself makes the faces compete. A local record of earlier
work suffices to explain the changed movement. Like and blank remain
indistinguishable by these two positive tests. A miss occurs even for
opposite signs. The readings do not identify an arbitrary writer,
a remaining second particle, a photon channel or a static field at
an independently known distance.
