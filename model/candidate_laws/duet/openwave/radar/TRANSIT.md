# What does the moving clock pay?

**A round trip hides two payments.** Compare inserting one clock
question before a crossing with inserting it after. The probabilities
of a later transfer give a cost of one unit going out and a refund
of one coming back. A second comparison tells how much the clock
turned. It predicts a change in the success of the next move.
The same change occurs on an accepted hold.

[Protocol and replay](transit.py) · [Readings](transit.json) ·
[Matrix identities](Transit.lean) · [Duet L0](../../SPEC.md)

## 2a · A short prediction

Start a double or vacancy at 0, singles elsewhere, blank seams and
nine reserve halves per home. Supply the [thermal](THERMAL.md) lower
hand at 0 and independent uniform upper pairs elsewhere. A local
ready answer adds one tick. A crossing appears on both homes' lists.

On a nominated face 0 answers R (ready) or W (wait). Match an
approved move to $j$. Score the next specified moving offer from
$j$ to a fresh neighbour when both answer ready. Use the other
setting at that last offer as a control. The two columns below
condition on the required addresses, first answer and first move.
They use **none** of the preparation or analysis words of the long
experiment. The receipt also gives joint probabilities, including
missed addresses.

| First move | After R | After W | Ground survival $h$ |
| --- | ---: | ---: | ---: |
| 0→1 | .722761563 | .719876767 | 1 |
| 0→4 | .722702373 | .720095849 | .935692194 |
| 0→6 | .722702373 | .720095849 | .935692194 |

The two signs give the same results. The first three entries in
each clock record below are its two ready probabilities and phase
magnitude. Write $p,q$ for the rates at 0 and $P,Q$ at $j$.
The thermal weights cancel the first transfer's ready filter.
With the earlier answer retained put $(a,b)=(p,q)$ or
$(1-p,1-q)$. The predicted ground fraction and next success are

$$
 g=\frac{h a+(1-h)b}{a+2b},\qquad
 d\,[P g+Q(1-g)].
$$

Here $d=\exp[(\gamma-4.5)/16]$ is the independent upper peer's
readiness. Pool R and W with their joint weights and the direction
effect disappears. Keeping them separate rules out the picture
in which every turn preserves the score. The equal change for
holds is exactly the [admission control](ADMISSION.md).
This does not identify recoil or free momentum.

## 1 and 2a · Measure a clock on the crossing itself

Do this on 0→1, 0→4, 0→6, their immediate retraces, 0→1→2
and 0→6→15, for both signs. First take one of nine four-letter
records at 0. After the last crossing take one of nine four-letter
records at the new holder. Finish with a specified successful
onward move. R and W keep the holder's reply on its lowest numbered
incident face. Sum the others. Letters a and b are approved holds
on the two contacts other than the departing or arriving one.
The first is oblique. Use contact a for the final move. The exact
lists in the program were selected for linear independence.

Keep all work and tag outcomes except on the outward leg of a
retrace. There require tag 4 at 0, summing work. Its probability
is half for the upper mixture. This fixes the single used on
return. All unused upper peers stay upper on a hold. All faces
remain stable before the terminal question. The largest possible
absolute circulation is two. The smallest incoming reserve is
seven halves before a fresh payment. Both alternatives are funded.

Every required question touches the current holder. Check at each
participating home that no other question intervened from opening
through its last specified event. Score a miss as zero. Divide the
joint probability by the address probability alone. In reverse
order accumulate the set of homes with a question still required.
At each step the exposure factor is 25 for the specified face or
13 for the load setting divided by the number of lottery entries
touching that set. Unrelated questions cannot change a pending hand,
price or incident comparison. This uses shared order and local lists.
No scheduler time enters the clock.

For the nine preparations and nine analyses form the unmodified
table $H$ and the two tables $H_{i,R},H_{i,W}$ inserting one
face answer at stop $i$, including both endpoints. The matrices
below act on the nine real coordinates of the lower hand's Hermitian
response. This sector is invariant on every listed comparison.
All measurements on a newly formed single act on the other hand.
The common seam phase on the triplet cancels in probabilities.

Across one step let $T$ be the successful transfer map, $R$ the
ready map before it and $P_0,O$ the rest of the preparation and
analysis. In this frame the same ready operation at the other price
is $cR$. The sign pays half the joint work $C$ and a scalar phase
drops out. Hence

$$
 A=O T R P_0,\quad B=O(cR)T P_0,\quad
 \frac{\det B}{\det A}=c^9,\quad
 C=\frac{2\log(\det B/\det A)}{9\beta}.
$$

Use the [separate measured slope](SPENDING.md). On the 26 crossings
the code compares every inferred value with the joint reserve
debit. Both outward legs on a two-step extension cost one each.
Every return refunds one. The axial crossing gives $B=cA$
entrywise. At the other two ports individual ratios depart from
$c$ by up to .00437. The determinant needs no commutation.
Lean checks these conditional identities and the rank obstruction.
Every base determinant excludes zero. A fixed linear account passing
all retained information through fewer than nine coordinates fails
on these panels. A larger classical memory remains possible.

## How the turn is read

Apply the [one-tick inversion](ONE_TICK.md) to
$H_{i,R}H^{-1}$ and $V_i=H_{i,W}H^{-1}$. The first three wait
power traces select the single and repeated wait amplitudes $a,b$.
The inferred log rate gap divided by the measured slope is one
work unit. The phase is .0625 radians up to conjugation and full
turns at every stop. Use the spectral projector

$$
 \Pi_i=\frac{(V_i-abI)(V_i-b^2 I)}{(a^2-ab)(a^2-b^2)},\qquad
 h=\sqrt{\operatorname{tr}(\Pi_i\Pi_{i+1})}.
$$

The projector at each cut is the ground-population projector
conjugated by the remaining readout. In the trace product those
readouts cancel except for the intervening crossing and its inverse.
The scalar and diagonal filters commute with the ground projector.
Unitary conjugation leaves $|\langle 0|U|0\rangle|^4$ under the
square root. This measures survival and leaves the sense of rotation
ambiguous. [A separate path](THROUGH.md) tests phase transmission.

Finally withhold an R before departure **and** W after arrival.
The prediction $H_{\rm end,W}H^{-1}H_{0,R}$ agrees with all 1,296
entries to within $10^{-27}$ absolute error. These are calculated
probabilities. The inversion encloses the inputs rounded to 70
decimals in 480-bit ball arithmetic. The independent native replay
checks four cells on each of 16 panels and every short comparison
for both terminal settings. Some long joint probabilities are below
$10^{-24}$. This is a finite implication with supplied preparations.
It gives no sample claim, proper time or inertial mass. OW-02, 03,
20, 21 and 30 retain their grades.
