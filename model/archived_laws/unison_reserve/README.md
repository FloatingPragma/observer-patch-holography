# Can receivers measure work when opposite loads meet?

At homes 2 and 4, two counters tell a direct encounter from
the same encounter after a trip. In Unison Reserve the difference
is three electrical units. The trip and the hand signs cannot
tell a three-unit supply from a five-unit supply. The counters
can. The final law remains open.

**This candidate fails the [fair split requirement](../REQUIREMENTS.md#repair-and-agreed-records).**
It tests a possible response to the
[closed route on Spindle](../unison_spindle/circuit_work/README.md).
It keeps the balanced outputs but biases their probabilities.
It gives no rest mass or proper time.

## 1 · Substrate

Here is the [rule](law.py). The preparation declares an upper
bound \(D\ge1\) on the smaller of the two counts of doubles and
vacancies. Half the number of homes works for any opening. Set
\(M=\lceil D/3\rceil\). At each contact orient gains toward the
lower address. Start its integer current \(x\) at zero. Each gain
\(f\) changes it to \(x'=x+f\). The three signed readings around
a home therefore sum to its change in load.

Use \(1/12\) of the [trace cost unit](../unison_loom/ACTION.md)
as the work unit. The central electric cost is \(x^2\). The bank
holds \(b=(M^2-x^2)_+\). Each double and vacancy carries an
allowance \(W/2\). A strict repair turns a double and a vacancy
into two singles. With \(I=1\) for such a repair and zero otherwise,
the two ends send out equal shares of
\[
 s=WI+\max(M^2,x^2)-\max(M^2,{x'}^2).
\]
Each end adds \(s\) half units to the incoming signal on that
port. It forwards the sum one slot ahead in its cyclic list of
three partners. All incoming signals refer to the preceding
commit. The relays permute these slots. Thus the sum of electric
cost, bank, carried allowances and travelling signals is exactly
constant. This construction prescribes the emitted amount by
subtraction. The counters independently test its transport.
It supplies no separate energy account for the apparatus, memory
or reset.

At an odd contact a move is possible only if it reduces \(|x|\)
or ends at \(|x'|\le M\). Give holding weight \(2b+y+1\), where
\(y\) counts the incoming half units at both ends on that contact.
Give an allowed move the same weight plus \(2(x^2-{x'}^2)\).
These are the numbers of ways to divide the available half units
between two labelled boxes. Use the relative weights as probabilities.
On a blank contact with \(M=1\) the chance of moving is \(1/4\).
The conditional fair tie requires \(1/2\), even after either
endpoint is renamed. This is a failure on the first contact.

The opening offers keep the Gaussian mean error of variance 3.
Their contrast has the original absolute size and the selected
sign. The link transports the Spindle hand, drifting by
\(\exp(x'Y/3)\) in the central direction. The loop traces are read
without a force kick. This changes the dynamics. No Spindle or
Loom measurement is evidence for Reserve.

### Settlement and the required supply

Only strict repairs can increase \(|x|\) beyond \(M\), by at most
one each. Before a strict repair \(|x|\le M+D-1\). Hence
\(W=2(M+D)-1\) suffices for \(s\ge0\), including the worst
increase of the square. A larger supply also works.

A double can reach a vacancy. To see this, orient each contact
in each direction in which a unit could move under the odd
capacity test. Suppose the set \(S\) reachable from all doubles
contains no vacancy. Every exit blocks sending. On every such
edge the signed gain accumulated inside is at most \(-M\).
The cut has at least three edges. Indeed the boundary of a
nonempty proper union of the triangles is nonempty and has
even degree at each corner, so it contains a cycle. Thus the
change in load inside is at most \(-3M\le-D\).

Inside, every home has at least one unit and at least one has
two. The change is at least one minus the opening number of
doubles. Outside there is no double and at least one vacancy.
By conservation the inside change is also at least one minus
the opening number of vacancies. Together these bounds give
at least \(1-D\), a contradiction.

Take a shortest directed path. All interior homes are single.
Ask for one forward hop per pass, holding elsewhere. Each
remaining path edge keeps its current until used. An earlier
strict repair also counts as progress. The positive weights and
the finite bound on signal counts give a uniform positive chance
of progress in a bounded block for a fixed sphere. Repeating
proves almost sure settlement with independent draws.

### A sharp one-pair test

For \(D=M=1\), three is the least sufficient allowance per pair
in this rule with the declared initial banks. On Level 0 put
two units at 0, none at 5 and one elsewhere. Use descending
ballot ranks from home 0. In the first pass send the extra unit
along 0, 1, 2, 3, 4. In the second return it to 0 and move the
vacancy from 5 to 1 after the appointment of 0 with 1. Hold at
the other odd contacts. All choices have positive probability.
Contact 0 with 1 then forces a strict repair with \(x=-1\)
and \(x'=-2\). Its bank is empty. The cost rises by three.
Two fails on this input. The direct control moves the vacancy
without the trip. The same strict repair then takes \(x=0\)
to \(-1\), paid entirely by the bank.

## 2a · Observer measurements and effective quantum fields

Homes 0, 19, 2 and 4 check the same delivery. The two signal
destinations 2 and 4 independently count each incoming half unit
with probability one half. They have no background counts by
design. The counters pass the signal without consuming it.
The closing electric meter adds independent noise of variance
three. Use the last 0 with 1 comparison in the delivered words.
The event index identifies a report and carries no duration.

At each setting, seeds 31900000 through 31900063 give 64
complete settlements. The supplied routes fix the encounters.
Each column compares settings with common random inputs.

| Supply | Route | Clicks at 2 | Clicks at 4 | Mean total | Emission from clicks | Mean closing | Predicted closing |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3 | Direct | 102 | 83 | 2.891 | 3 | −1.461 | −1 |
| 3 | Trip | 0 | 0 | 0 | 0 | −2.026 | −2 |
| 5 | Direct | 165 | 139 | 4.750 | 5 | −1.461 | −1 |
| 5 | Trip | 65 | 50 | 1.797 | 2 | −2.026 | −2 |

For each row, [invert the binomial tails](report.py) at 2.5%
each for \(128s\) trials. Each 95% set for the integer emission
has one member. These are individual intervals. The standard
error of each closing mean is 0.217. The direct reading misses
its predicted mean by 2.13 standard errors. Its repetition at
the higher supply uses identical noise. The trip misses by 0.12.
The current comparison alone has limited precision. Ignoring the
field change would predict the same emission on both routes.

### Ordinary releases

Use the full capacity for arbitrary openings and the unconditioned
offers. Take 16 consecutive seeds starting at 31910000 for
Level 0 and 31911000 for Level 1. No coefficient is fitted.
The log scores sum the natural logarithm of the probability of
each actual odd decision relative to the indicated alternative,
conditional on earlier reports and the declared rule.

| Level | Settled | Strict | Odd | With signal and a choice | Blocked | Gain over fair | Gain over omitting the signal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 16 | 30 | 432 | 14 | 0 | 0.294 | 0.029 |
| 1 | 16 | 164 | 6221 | 620 | 0 | −0.119 | 0.043 |

These releases resolve neither alternative. Their large banks
leave little change in the probabilities. The opening bound is
an apparatus setting. The one-pair supply cannot be transferred
to another capacity without a further argument.

## 2b · Emergent consensus universe

For one double and one vacancy, all histories before their strict
repair have zero signal and \(|x|\le M\). Induction on the
contacts shows that the two supplies give the same distribution
of paths, electrical readings and signs, including the closing
hand. In the strict pass the first outgoing signal reaches the
next contacts only after the load decisions. The counters can
distinguish the supplies while the motion cannot. This is a
failure to identify inertia from the released work.

There is a second ambiguity. Add \(\lambda\) to each double's
allowance and subtract it from each vacancy's. For
\(|\lambda|\le W/2\) all allowances stay nonnegative. Every
transition and reading stays the same since the difference in
their counts is conserved. Equal shares are a choice. Even
perfect knowledge of the pair budget cannot weigh either
carrier individually. The evidence leaves the physical clock,
recoil, momentum balance and particle identity open.

## Replay

Use the [Collider checkout and environment](../unison_loom/circuit_work/README.md#replay-both-laws).
The [release](release.py) sends the selected offers to the
Collider, checks the opposite order of disjoint comparisons
in NumPy, saves the triples and reconstructs the [readings](measure.py)
from the deliveries. Run with a fresh output directory, then
replay without the Collider and compare the files in the same build.

```sh
python -m model.candidate_laws.unison_reserve.release out "$LDC"
python -m model.candidate_laws.unison_reserve.release out
python -m model.candidate_laws.unison_reserve.report out
```

The manifest SHA-256 is
`3d5e670bed16898614a69f247f3f0a8627a855c5cc53b9d6ce13588e0b4ed939`.
