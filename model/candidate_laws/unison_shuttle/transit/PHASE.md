# A random transfer and the next two loop readings

## 1 · Fixed comparison

Use ordinary L3 Shuttle settlements 717002, 818010, 919006 and
1020040, separately. Other tests have used these surveys. Receiver
0 reads the shared survey at its seal, verified at receiver 1279.
One active label at each origin counts $\pi/(6\log 3)$ on that
origin's reference. No new simulation. The number of eligible
offers is known. Fix the tests before calculating the contrasts.

An **eligible** edge has an odd entering sum and is both homes'
last contact on that write. No later contact can depend on
its spare. Use the winner sign $R_e$, positive when the lower
numbered home wins. Its signed gain $f_e$ is its conditional
mean plus $R_e/2$. Conditional on the other offers, all selected
signs remain fair and independent. Every selected edge exchanges
the same two possible loads in one order or the other. The stop
bit and all other gains are unchanged. Start at write 2 because
the initial links use the first offers themselves.

## 2a · Two complex meters

Let $A$ be the signed circulation matrix in the recorded ring
sense, and $x_j$ the two complex trace observations at write $j$.
The block factors are $d=(1/9,-1/6)$. To remove an edge vector
$g$ multiply the two channels by $\exp(-i d A g)$ componentwise.
Set $u=R/2$ on eligible edges and zero elsewhere. For each
$t=2,\ldots,T-1$ test the following.

* Same write. Use $x_t$ unchanged.
* Next write. Use $x_{t+1}$ after removing $f-u+a u$ for
  $a=0,1,-1$. These test absence, calibrated rotation and
  reversed rotation of the selected contribution.
* Nonincident. Use the next-write $a=0$ response. Shift each
  corner score by half the number of corners in address order,
  zeroing any target touched by any eligible edge. The shift
  tests other addresses, with no physical range assigned.

For each test use two real scores per corner. The first is
$(2\Im x_3-3\Im x_2)/5$ on the tested traces. The second
uses the same combination after multiplying each tested trace
by the conjugate of a prior reference. For the next write,
take $x_t$ rotated by $d$ times the circulation of the mean
of up to four latest closes through $t-1$, advancing each
to that label by the intervening transfers. For the same
write simply take $x_{t-1}$. Normalize the first score by
2 and the second by 6. Pull each score back with $A^\top$.
These are weights. No assumption that the references predict
the exact next trace is needed.

On each score let $S_t=\sum R_e q_e$ and $V_t=\sum q_e^2$
for the eligible weights. Use the factor
$\exp(\lambda S_t-\lambda^2 V_t/2)$ for both signs of
$\lambda=2^{-j}$, $j=2,\ldots,8$. Multiply over writes.
Average equally over the rates, signs, two scores and two
durations (through label 64 or through the whole history).
Report the natural logarithm of this mixture and the individual
scores. Only the mixture is used for decisions.

### Secondary power comparison

Use all odd contacts, including those with later contacts.
Remove $a f$ on the next write, $a=0,1,-1$. This changes
the null to a joint rotation for all gains. The earlier
unrotated reference and score choices are the same as for
the next-write tests above. Reveal coins in legal order.
An edge's odd eligibility is then predictable. Replace
each write factor $F$ by $1/16+(15/16)F$ and divide the
final mixture by 16, to allow for a last write without a
following reading. Retain that conservative division also
for the short duration. Allocate 0.01 across 32 tests in
total, five primary and three secondary per survey. Reject
for a mixture at least 3,200.

**2b · Interpretation.** A dependence on a fresh offer at
the next origin label can separate a field response from a
prediction using the earlier history alone. A same-write
or nonincident rejection would challenge the interpretation.
No conversion of a delay into distance, synchronization,
wave velocity or stress coupling is assumed.

<!-- End of fixed comparison -->

## What the four surveys establish

**Two receivers can verify that an isolated fair sign affects
the next reported loop on 818010 and 1020040.** On 717002
and 919006 the comparison with zero is inconclusive. All four
distinguish the calibrated sign from its reversal. Every
same-write and nonincident control stays below threshold.

[Measured scores](phase.json) · [Receiver 0](phase.py) ·
[Receiver 1279](audit_phase.py) · [Controls](test_phase.py) ·
[Electric measurements](ELECTRIC.md)

Each number below is a natural log of an e-value. Reject above
8.071, the rounded value of $\log(3200)$. Each row is a
separate settlement. The actual decisions use the full precision.

| Start | Eligible offers | Same | Other corners | Next absent | Calibrated | Reversed |
|---|---:|---:|---:|---:|---:|---:|
| 717002 | 14,662 | −1.022 | −0.539 | 5.582 | −0.834 | 39.339 |
| 818010 | 3,234 | 0.634 | −0.496 | 8.313 | −0.705 | 38.405 |
| 919006 | 7,199 | 0.275 | −0.813 | 1.230 | 1.072 | 26.319 |
| 1020040 | 12,270 | −0.827 | −0.892 | 12.075 | −1.009 | 55.123 |

The following broader comparison allows later contacts on
the same write to respond to earlier signs. All four surveys
reject zero and reversed rotation here. No single edge's
contribution can be isolated from this second table alone.

| Start | Odd offers | Next absent | Calibrated | Reversed |
|---|---:|---:|---:|---:|
| 717002 | 101,065 | 198.085 | −4.102 | 755.385 |
| 818010 | 22,911 | 185.346 | −3.768 | 592.455 |
| 919006 | 50,308 | 169.124 | −3.923 | 673.273 |
| 1020040 | 84,034 | 183.146 | −3.608 | 734.524 |

### Why a fresh sign tests a turn

The [repair sequence](../law.py) evaluates the current loops
before applying the transfer. At $t\ge2$ the existing links
are already assigned. The fresh offers also rotate the hands,
but those hands do not write back into the transport. In
[the field step](../../unison_loom/connection.py), the gain
adds $fY$ to the electric generator. The two blocks of $Y$
are scalar, with imaginary coefficients $1/3,-1/2$. Thus
$fY$ commutes with the remaining generator. The drift step
of $1/3$ supplies a factor $\exp(i d f)$ on each directed link,
conjugated for reversed traversal. Multiplying around a loop
gives the circulation in the plan. All noncentral evolution
can be left unknown. This is a prediction about the measured
traces, made without reading any link matrix.

The selected contacts are disjoint. Their eligibility and
$f-u$ can be computed without their winners. Every eligible
split leaves a vacancy or a double at one endpoint. Since
total load equals the home count, another active write is
guaranteed. The tested next-write null says the joint law of
the traces after removing the indicated turn is independent
of the selected signs given the earlier history and remaining
offers of this write. Untouched corners require no turn from
the selected edges. The calibrated null follows from the
factorization above and the independent circular Gaussian
errors of each complex trace. Removing a hypothetical phase
does not require the observer to know those errors.

Under a tested null reveal the score weights before the
selected signs. Conditional on these weights and all earlier
information, the product has expected value at most one by
$\cosh x\le\exp(x^2/2)$. The scores can overlap in corner
space. There is no need to count independent corners.
The next loop errors can be reused as part of the following
reference. They are independent of the following offer
signs. Keep the path up to this write. Conditioning on the
entire later route would generally spoil the randomization.

For the secondary null the dephased traces must be independent
of the full current offer draw, including a potential readout
of the updated links if consent stops the run. This last
readout is a mathematical extension only. No such measurement
is supplied to the decoder. Given those traces the next odd
eligibility is known just before revealing that contact's
winner. The successive sign bounds multiply in legal order.
At consent the missing write factor would have been at
least $1/16$, regardless of all outcomes. The reported
product divided by 16 is therefore bounded above by the
complete stopped product, also for a duration that ended
before consent. Nonnegativity and truncation at deterministic
lengths give the expectation bound at finite consent. This
does not require a distribution for the settling length.
Averaging and the union bound give the stated threshold.

An independent calculation from receiver 1279 uses the
higher endpoint's words, reconstructs signs from triangle
order and rotates the real quadratures by sines and cosines.
All 32 decisions agree. The candidate turn is an explicit
prediction of this interaction. Its compatibility alone
does not identify a unique gain or an exact arrival time
within the reference interval. The surveys are available
at seal. A detected dependence between successive origin
labels supplies neither a measured radial distance nor a
choice between a surface and a volume.

### Replay

Run from the repository root against the four pinned archives.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.phase" "$@"
python -m "$p.audit_phase" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_phase.py
~~~
