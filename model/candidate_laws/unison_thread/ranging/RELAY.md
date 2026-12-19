# A two-turn clock reading at the reply

**On 255 actual replies the turnaround reads a hand freshly reset
at the relay.** The reading occurs when the turnaround sends the
reply, whether the original sender ever sees it or not. On the
one matched high and low route the two signs identify no rate
difference. The hand read at the reply has a different history
from the load sent back.

[Follow-up plan](RELAY_PLAN.md) · [Observations](relay.json)
· [Matched pair](markers.json) · [Sensitivity](power.json)
· [Electrical calibration](CALIBRATE.md) · [Other wait lengths](DURATION.md)

## 1 · Which hand does B read?

Begin with every emission in the [late experiment](README.md)
on three ordinary random Thread settlements. M forwards a
deviation from sender A to turnaround B on write $r$. Require M
to finish that write on a changed single. Thread reads and
resets its hand. Check every later contact of M until B sends
the deviation back at $s=r+2$. M stays single. The return contact
has odd total and a transfer. The same operation sends M's hand
in the other direction to B. Check B stays single from that
contact through its read. Every such hand has advanced twice on
**M's** reference clock, $\pi/(6\log3)$ per active write. It
experiences all three pulses on M at $r+1$, the pulses up to
and including the swap on M at $s$, the link and all of B's
remaining pulses on $s$. It has no extra free turn on B.

| Start | Replies | Distinct B readings | Positive | Also traced back to A |
|---|---:|---:|---:|---:|
| L3-1573001 | 105 | 105 | 14 | 73 |
| L3-1573002 | 36 | 35 | 2 | 24 |
| L3-1573003 | 115 | 115 | 26 | 87 |

One relay changes load during the interval. Its marker fails
and the [record](relay.json) retains the reason. The selection
uses no B answer or later display at A. Each $(B,s)$ is distinct
within a start. The two receivers at 0 and 1279 agree. These are
follow-up readings of the [same histories](../compass/README.md).
No new repair or repeated instrument draws entered the table.

## 2a · Can the two matched replies resolve slowing?

On L3-1573003 the route 794 → 817 → 819 occurs in both angular
cost groups with the same sign of deviation. All three homes
also verify the active reports at their own seals. At 817 the
forwarding words are 52, 68, 40 in both cases. On each reply it
makes the exchange at its third slot. At 819 the words are 70,
70, 68 in the first case and 68, 40, 40 in the second. The latter
adds two pulses after the exchange.

| Group at launch | Reset at 817 | Sign at reset | Reply at 819 | Sign at reply | Display at 794 | Took it |
|---|---:|---:|---:|---:|---:|---|
| Low | 188 | + | 190 | − | 191 | Yes |
| High | 1070 | − | 1072 | − | 1073 | No |

The three-label return and two-label hold on each trip were known
from the contacts. An additional binary measurement is available.
To see its resolution, calculate the two incident amplitude
vectors $v,w$ just before the link using the six actual pulses,
the common reset and two proposed rates on M. No answer enters
this calculation. For any common continuation and binary effect
$0\le P\le I$, the probability difference is at most

$$
 |\mathrm{tr}\,P(vv^\dagger-ww^\dagger)|
 \le\sqrt{1-|\langle v,w\rangle|^2}.
$$

The difference matrix has trace zero, rank at most two and satisfies $\mathrm{tr}(D^2)=2(1-|\langle v,w\rangle|^2)$.
Its positive eigenvalue gives the bound, attained by its positive
projector if arbitrary analysers are allowed. The native instrument
may have less power. With an unconstrained rival phase per crossing
we may align the two block inner products. Replace the modulus of
the sum by the sum of moduli for this particular rival. This is
a limit on discrimination when the phase is left open. The actual
electrical phase may be more constrained.

| Rate 1 versus | Low, fixed | High, fixed | Low, phase aligned | High, phase aligned |
|---|---:|---:|---:|---:|
| 0 | 0.83511 | 0.81983 | 0.29135 | 0.25695 |
| 0.8 | 0.20326 | 0.19669 | 0.06164 | 0.05473 |

The two signs at 819 are genuine. Both lie beyond the verified
range of the independent link calculations. We withhold their
[calibrated likelihoods](CALIBRATE.md). If every crossing
instead receives an unrestricted independent block rotation,
both block norms remain $1/\sqrt2$ under every rate. A special
unitary in each block can map either incident direction to the
same chosen outgoing direction by completion to orthonormal
bases and adjustment on the complement. That nuisance model can
match the entire answer distribution at a single setting per
rotation. A rate test needs actual constraints on those rotations.

## 2b · A limit on a cost-dependent comparison

As a separate sensitivity calculation use the [measured angular
template](../compass/LATE.md) as in the [seal test](../last_clock/README.md).
For the two advances of M, take the predicted dipole costs $e_t$
at the immediately preceding closes $r,r+1$, in the unit-gain
calibration, and compare rates $1$ and $1/(1+\beta e_t)$.
All downstream gates are identical between rivals. This assumes
a specified assignment of the measured band to the clock. It
supplies no gravitational coefficient. It uses the identified
origin labels, without synchronizing elapsed times.

Conditional on the contacts and gates, each reading starts at a
reset, no later operation depends on the sign and the draws are
independent. Tensor products here encode the resulting product
of probabilities. Their squared overlaps multiply. Thus for
the **255 reply signs alone** a bound on total variation is
$\sqrt{1-\prod_i(1-d_i^2)}$ where $d_i$ is the individual bound.
This upper bound also holds for every decision using those signs.
At size 0.01 add 0.01 and cap at one to bound power.

| Supplied $\beta$ | Common calibrated continuation | With a compensating phase per reading |
|---:|---:|---:|
| 0.00001 | 0.000261 | 0.000069 |
| 0.0001 | 0.002610 | 0.000689 |
| 0.001 | 0.026033 | 0.006867 |
| 0.01 | 0.250784 | 0.067145 |
| 0.1 | 0.994484 | 0.518028 |

These are upper bounds, rounded up. For example, even with
calibrated gates, a test of size 1% has power below 3.61% at
$\beta=0.001$. A null at that scale is uninformative. No bound
applies here to other clocks, records of beam area or a theorem
that establishes a different response from independently measured
premises.

## Reproduce

Use the original archives in [the settlement guide](../compass/REPLAY.md).

~~~sh
d=model/candidate_laws/unison_thread/ranging
p=model.candidate_laws.unison_thread.ranging
python -m "$p.relay" ../runs/thread-compass-157 | cmp - "$d/relay.json"
python -m "$p.relay" | cmp - "$d/markers.json"
python -m "$p.power" | cmp - "$d/power.json"
python -m pytest -q "$d"
~~~
