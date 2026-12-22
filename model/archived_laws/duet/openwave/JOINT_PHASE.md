# Two probes detect a correlation that either one misses

When 0 and 1 cancel, observers 6 and 5 can each receive a fresh
phase answer by sending in a surviving probe. The two preparations
give the same readings at either detector alone. The mean product
of their phase scores changes from **+.171446 to −.171446** on the
specified contacts. Averaging independent signs gives zero.

The two sharp records at cancellation explain the subsequent
difference completely. This distinction matters for OW-08 and
OW-29. Two correlated responses leave the number of photons
and the presence of a transverse wave unresolved.

[Exact comparison](joint_phase.py) · [Probabilities](joint_phase.json)
· [Free exits](joint_phase_sample.py) · [Counts](joint_phase_sample.json).

## 2a · What changes at the source?

Use [Duet L0](../SPEC.md). Home 0 has a vacancy, 1 has a double,
6 and 5 each have another double. Every other load is single.
Prices are 3 except 3.5 at the two probes. All edges are blank.
All hands except 0 and 1 start in $e_4$. Use the ordinary lottery.
A ready answer adds one tick at the answering home.

Call $R$ the event that 0 and 1 share their first question, a
setting-1 load comparison with both ready. The [strict calibration](STRICT.md)
inverts the ready filters and the two port turns separately at
opening. Use the ground $|0\rangle=e_0$ and upper
$|1\rangle=\phi_h e_3$, with $\phi_h=1$ at even homes and $i$ at
odd homes. These are the local phase detector conventions. In the
absence of the joint sign the chosen inputs would arrive at 0 and 1
just before the work measurements as

$$
 \frac{|0\rangle+ir|1\rangle}{\sqrt{2}},\qquad
 \frac{|0\rangle+isr|1\rangle}{\sqrt{2}} .
$$

Here $r$ is a hidden fair sign. The two experiments use $s=+1$ and
$s=-1$. A control uses two independent fair signs. Thus the
correlation of the launch settings is supplied. Each local input
mixture is the same. No sign command is given to either probe.
The arms have the same release probability
$P(R)=(13/250)\times .8040780954=.0418120610$.
Earlier offers avoiding both endpoints can occur.

On $R$ the two signed loads become singles, the edge gains unit
squared cost, and both prices rise to 3.5. The load cost falls by
two units. The two pre-existing probes survive. Both source observers
are now at ready tick one.

### The cancellation records

The native strict sign multiplies the $11$ component by $-1$.
For a phase answer write $X=+1$ on tag 0, $-1$ on tag 3 and zero
otherwise. At the two source homes only the first two outcomes occur
in the calibrated comparison. With $w_{k0},w_{k3}$ the work detector
probabilities for label $k$ on $e_0,e_3$, put

$$
 b_k=(w_{k0}+w_{k3})/2,\qquad c_k=\sqrt{w_{k0}w_{k3}},\qquad
 \eta=\sum_k c_k=\frac{2+2\sqrt{22}}{15}=.75872210\ldots .
$$

The columns of probabilities for work labels $0,1,3$ are
$(11,2,2)/15$ and $(2,2,11)/15$. Expanding the four amplitudes
$(1,isr,ir,s)/2$ in the two local phase bases gives

$$
 P(k,l,X_0=x,X_1=y\mid R,s)=\frac{b_k b_l+sxy\,c_k c_l}{4}.
$$

Even after both work labels are given, the individual signs are
fair. The whole work table agrees. The product mean after summing
work is $s\eta^2=\pm .57565923$. With independent input signs it
is zero. Two other calculations give zero as well, dephasing
the preparations or omitting the strict sign in the operator.
Only the latter changes the law. The [check](joint_phase.py)
compares these predictions with the joint instrument and enumerates
the executable's positive first phase branches for both $s,r$.

## 2b · Send in the probes

On the next question at 0 match the first question at 6, a both-ready
move of its double to 0. Likewise match 1 and 5. The two moves
can occur in either order. They each cost one unit on a new edge.
All four prices are now 3. The remaining doubles are at 0 and 1.
Each probe hand moves inward. The **single going the other way**
gets a new work and phase measurement at the outside home. Each
outside observer reads this on its own first tick. Compare only
these two fresh $X$ answers. Neither observer needs the source
tags or the other's source records for the score. Match the trials
later by the common launch and handoff keys.

A local calibration supplies the gain $g$ for each side. Give
the departing single its tag-0 ray and calculate the mean $X$
at the new address, conditioning on the move and summing every
work reply. Starting with tag 3 gives $-g$ and equal move probability.
The two gains for 6 and 5 are .62830499 and .47401334. Thus the
predicted product is $s\eta^2 g_6g_5$. The calculation builds the
full five-by-five probability maps and independently checks all
input tags and work outcomes against the executable. In particular,
the full individual output distributions agree on reversing $s$.

| Probes | Receivers | First outside product for $s=+1$ | Product back at 0 and 1 |
|---|---|---:|---:|
| Doubles | 6 and 5 | +.171446 | +.072310 |
| Vacancies | 6 and 5 | +.253188 | +.125766 |
| Doubles | 6 and 2 | +.122307 | −.012995 |
| Vacancies | 6 and 2 | −.047896 | +.002684 |

Every entry reverses for $s=-1$. The independent control gives
zero throughout. In the return column each probe next retraces
its own edge, paying back the edge cost into the reserves. The
prices and edges return to their values just after the strict
event. Each endpoint is on its third tick. The intermediate sharp
answers are summed. The [live link](RETURN_LINK.md) and a second
turn both enter the return. A change of sign between columns alone
would be ambiguous as a propagation phase.

Each entry is a conditional mean. For either receiver pair the first
two transfers together with $R$ have probability .00005492914 per
opening. The first row therefore gives a mean of $+.00000941736$
including all misses as zero. Requiring both returns reduces the
match probability to about $1.51\times10^{-7}$. No simultaneous
order of the two arms is required. At each stage divide the next
specified setting's probability $13/1200$ by the chance of touching
any home with questions left, then sum over all allowed orders.
The two return paths have six interleavings. Offers missing all
pending homes can be integrated out. Every successful move includes
both ready probabilities.

### Let both incoming signs travel first

For double probes repeat with the vacancy starting at 4 and the
cancelling double starting at 2 for the 6,5 comparison, or 5 for
6,2. The six homes $0,1,2,4,5,6$ start at 3.5, every other home
at 3. The two source addresses 0 and 1 start single. Match the
two incoming moves, vacancy to 0 and double to 1, on the first
questions of the two incoming pairs. Invert each incoming turn
and ready filter in the preparation to give the same calibrated
hands on arrival. The detectors at the vacated addresses measure
the original spectator hands. All their outputs are retained
in the sum.

The two source observers each record the arrival at tick one,
the strict event at tick two and the receipt of the outside
probe at tick three. The extra signed edges are distinct from all
the later contacts. At the strict event the prices, hands and
incoming link agree with the original comparison. The executable
checks the arriving ray on every positive detector branch. The
same outside predictions follow, at match probability
$4.1788\times10^{-8}$ per opening. The demonstration uses selected
histories. It supplies no free-flight rate.

## 1 · Which part of the signal can propagate?

The [coarse record](BACKREACTION.md) keeps the price, offer,
turn, load, work, ready or wait and every tag except that 0 and 3
are merged. Once a signed load trades places with a single, the
single is measured. It always remains a single on every further
transfer. It cannot split. Follow the two released singles using
the directions opposite to the signed transfers. Quiet turns act
separately even when both singles take part.

Take one of these lines just after a tag $0$ or $3$. Its two
possible rays are distinguished by the relative sign of the
triplet and doublet. Until its next sharp measurement, the same
coarse history gives the same probability for both choices.
The normalized rays remain $u\pm v$ with $u$ in the triplet and
$v$ in the doublet, and $\|u\|^2+\|v\|^2=1$. The readiness
filters and quiet turns preserve this split, as do the turn and
link on transfer. The executable reconstructs the plus ray from
the local record. A sign carrier arriving on a transfer has no
sharp phase measurement on its own hand.

Write $a=u_0$, $b=\bar\phi_h v_3$ at the receiving home $h$.
For work answer $k$ and a merged phase result $\{0,3\}$ the
probability and signed difference for the plus input are

$$
 p_k=w_{k0}|a|^2+w_{k3}|b|^2,\qquad
 d_k=2c_k\,\operatorname{Re}(a\bar b).
$$

The minus input has the same $p_k$ and opposite $d_k$.
Thus given that coarse answer, the fresh sign has conditional
mean equal to the incoming sign times $d_k/p_k$. An impossible
answer is omitted. On any other tag the signed response is zero
and the two alternatives coincide. No later measurement can
restore that lost dependence.

These conditional transitions are the whole channel for the
difference between launches. At fixed source tags, every subsequent
probability is identical across the two launches on the matched
preparations. Even if a reader has access to the complete later
work and movement records, the remaining contrast can be generated
by two classical signs drawn at cancellation, then updated by
these local probabilities. This describes the **later records**.
It does not replace the [joint phase test at the strict gate](STRICT.md)
or infer a separable preparation before the sharp measurement.

### A bound for arbitrary delays and paths

The average absolute gain of one fresh read is bounded by

$$
 \sum_k |d_k|\le 2|ab|\sum_k c_k\le\eta .
$$

This is uniform over the earlier block vectors and the ledgers.
Unmeasured offers, waits and holds can affect the next gain but
make no new copy of the sign. A specified fine outcome is never
used to choose a continuation. Given a coarse history $H$ including
both original work readings, let $C_H$ be the conditional mean
product of the two current signs, taken as zero once a line loses
its binary dependence. Just after cancellation,
$E[|C_H|\mid R]=\eta^2$ by the work table.

Each subsequent sharp transfer updates at most one line. Its
conditional multiplier is the gain just computed, independently
of the other hidden sign given the chosen coarse branch. All
other operations preserve the conditional mean. Hence if $J$
counts the fresh transfers, $|C_H|\eta^{-J}$ has nonincreasing
expectation, also when each arm stops on its own coarse records.
One can freeze a terminal sign while the other line continues.
Later coarse answers on the finished arm carry no information
about that sign.

Score the product at one selected terminal read on each line,
optionally multiplied by a coarse weight of magnitude at most
one. Hide all intermediate fine tags. For at least $n,m$ fresh
transfers on the two lines, the absolute mean **per release** is
at most

$$
 \eta^{2+n+m}.
$$

For unbounded stops first truncate the proposal tree, scoring
unfinished trials zero. The bound passes to the limit for the
bounded scores. No trajectory must be assigned a shared elapsed
time. This bound includes all misses. Dividing by the frequency
of a selected branch can amplify its conditional contrast.
Selecting attempts using earlier fine signs, sending their copies
or retaining the best of several fine products is outside the bound.

### Count intervening ticks too

On each active line define $V=2\|u\|\|v\|$. It starts at one after
a mixed sharp tag. A ready or wait answer changes $V$. Multiplying
the new $V$ by the answer probability gives the old $V$ times the
geometric mean of the two probabilities conditional on the separate
blocks. The [ready and wait inequality](PHASE_LIMIT.md) therefore
allows a further factor

$$
 a=\frac{2\sqrt{r_*}}{1+r_*}=.99872302\ldots,\qquad
 r_*=\exp[(1-\gamma)/16]
$$

for each ready answer on the incoming single. At a sharp transfer,
$\sum_k|d_k|\le\eta V$ just before projection. The surviving
mixed tags reset $V$ to one. Multiply the previous argument by
the two active $V$ values and $a^{-N}$ with $N$ the accumulated
ready answers. Upon the chosen final read of a line freeze it
with $V=1$ or zero dependence. Since a shared comparison filters
the two hands separately, both inequalities still apply if both
answer on the same offer.

Thus one can use $\eta^{2+n+m}a^N$ whenever $N$ is a lower bound
on the sum of the two counts from release through the chosen reads.
Every transfer requires one such tick. **23 sharp transfers in
total** suffice for an absolute mean below .001 per release.
Even with just one transfer each, 4,542 total ready answers suffice.
These are bounds on sensitivity to the specified joint phase,
without a probability claim that such a long route occurs.

## 2a · Free exits, with a local deadline

Use the two doubles at 6 and 5 and condition only on $R$. Count up
to eight further questions at each of 0 and 1, including waits.
On each side take the first move of its single. Require that the
two destinations be distinct and outside 0 and 1. Score zero on a
miss. On a hit multiply the two new phase scores by the sign of
the product of the two reconstructed gains $d_k/p_k$. Other phase
tags have zero score. This polarity correction depends on the
local coarse histories, with both work answers on the transfer
lines included. The raw signs, both launch tags and $s$ are hidden
from the calibration.

Given these records the predicted mean score is
$s\eta^2 |g_L g_R|$, setting an absent gain to zero.
Consequently the mean multiplied by $s$ is **nonnegative for every
route** after averaging the hidden signs. The exact 6 and 5 match
already gives a lower bound by dividing its absolute signed mean
per opening by $P(R)$. Using the preceding upper bound yields

$$
 .00022523 \ \le\ sE[\text{score}\mid R,s]\ \le\
 \eta^4 < .331384 .
$$

The lower end uses only a subset of the matched launches. No
measurement of such a small mean in a modest sample is assumed.

### Direct detector runs

The [sampler](joint_phase_sample.py) draws the ordinary lottery until
the first offer touching 0 or 1. It retains all earlier offers.
The conditional event at that point is the specified strict setting
with both ready. Because neither source has yet been touched, the
likelihood of this selection is constant across the preceding
histories. The code samples all work and phase answers there and
the unmodified lottery afterwards. It reads the registered answers
in [the executable](../candidate.py). The forecast uses the local
calibration, with no simulator hand readout. The errors below are
conditional standard errors for the sampled coarse histories.
Each nonzero product has conditional variance $1-\mu^2$ for its
forecast $\mu$. A zero score from a missing or erased path contributes
no variance.

| $s$ | Conditioned launches | Two outside exits | Scores −, 0, + | Observed mean | Forecast | Standard error |
|---|---:|---:|---|---:|---:|---:|
| +1 | 2,048 | 198 | 82, 1,869, 97 | +.00732 | +.00810 | .00649 |
| −1 | 2,048 | 210 | 102, 1,865, 81 | −.01025 | −.01017 | .00653 |

Some double exits give zero because at least one phase tag is
outside the mixed pair. The difference is .01758, compared with
.01827 predicted **given the observed coarse paths**, with
conditional standard error .00921. The forecasts do not predict
how many paths reach the two receivers.

Both sample signs agree with the calculation. The sample alone
is weak evidence against zero. As a descriptive check under
independent fair launch signs, conditional on the coarse paths
each nonzero product agrees with its assigned arm with probability
one half. Of 362, 199 agreed. The two-sided binomial probability
$2\sum_{j=199}^{362}\binom{362}{j}/2^{362}$ is .06568. This check
was added after the runs. The positive lower bound follows from
the complete branch argument, independently of the sample signs.

## Can motion before the meeting change the outside answers?

**Yes.** Keep $s=+1$. Let the vacancy visit 4 and return before
cancelling. Compare with moving only reserve along the same edge.
The incoming signs see the **same price on every one of their ticks**.
The mean product recorded at 6 and 5 is negative after the trip and
positive in the stationary control. This separates the motion and
turns from a clock that uses only those prices and tick counts.

[Calculation](meeting_phase.py) · [Full tables](meeting_phase.json).
These are conditional predictions for explicitly matched local
histories, separate from the 4,096 first-meeting histories.

| Before the strict comparison | Earlier ticks on vacancy, double | Setting | Product at 0 and 1 | Product at 6 and 5 |
|---|---|---:|---:|---:|
| Immediate | 0, 0 | 1 | +.575659 | +.171446 |
| Immediate | 0, 0 | 0 | +.323808 | +.094500 |
| 0 waits, 1 ready on 0–1 load | 0, 1 | 1 | +.369551 | +.110061 |
| 0 waits, 1 ready on 0–1 load | 0, 1 | 0 | +.188058 | +.055260 |
| Vacancy out and back | 8, 4 | 1 | −.185397 | −.054742 |
| Vacancy out and back | 8, 4 | 0 | −.043285 | −.012416 |
| Reserve out and back | 8, 4 | 1 | +.091767 | +.027331 |
| Reserve out and back | 8, 4 | 0 | +.090704 | +.026235 |

The last four histories begin with four both-ready half-unit
payments, $6\to0$, $5\to1$, $1\to0$, $0\to4$. Compare the
vacancy's two both-ready moves $0\to4\to0$ with reserve transfers
$0\to4\to0$. Undo the original four payments in reverse order.
Match each participating home's own list through its last required
event. The outgoing and returning vacancy moves carry the same
hand. The new singles undergo the native measurements. The code
checks a positive branch for those earlier measurements. Their
answers concern only the spectator, left at 4 at the end of the
trip. Home 4 does not participate further in the matched records.

In both cases the vacancy's price list is
$(3,3.5,4,3.5,3,3.5,4,3.5)$ and the original double's is
$(3,3.5,3,3.5)$. These are **holder** counts joined by transfers.
At the meeting the loads, reserves and signed edges are restored.
The two outside probes make the specified incoming moves on their
third questions, each at its third ready tick. On these paths the
source product conditions just on the successful meeting. The
outside product additionally conditions on the two probe moves.
The calculation includes the change in match probability with
the intermediate tags. For example at setting 1 the two outside
moves are both admitted with probability .691555 for the traveller
versus .685619 for the stationary control given their offers.

Reversing $s$ negates all products in this table and preserves
the individual marginals **within** each history. Changing the
history itself need not preserve those marginals. Turn, transported
link, and detector effects are present together. The comparison
does not isolate a spatial wavelength or field strength.

### The general strict formula

Remove the first-meeting restriction. Use the original opening
with **two double probes** and keep the hidden fair $r$.
Follow the original vacancy and double by their signed handoff
records. Before cancellation a moving sign carries its hand intact
through the swap, up to known filters, port turns and the link.
Only a single going the other way receives a sharp answer. None
of these earlier readings reveals a relative sign between blocks,
by the [travelling-hand factorization](CARRIED_CURRENT.md).
This remains true if both launched inputs are followed, since
before the first strict event there are only local filters and
turns, swaps and sharp readings of other hands.

If the vacancy cancels with another double first, there is no
vacancy left. No later measurement of the original double can
resolve its relative block sign. The two choices of $s$ therefore
give the same law in that branch. Otherwise, at the meeting of
the two original signs, reconstruct their hands using $r=s=+1$.
Include the ready filters, the turns, the actual transported
link, the swap and the work filters, leaving out the joint minus
for this calculation. These factors respect the two blocks,
and the joint minus commutes past them. In each receiver's own
phase frame let $a_i,b_i$ be the resulting amplitudes on $e_0$
and $\phi_i e_3$ for the observed work branch.

Conditional on the two work results and both tags being in
$\{0,3\}$, set

$$
 q_i=\frac{2\operatorname{Im}(b_i\bar a_i)}
              {|a_i|^2+|b_i|^2}.
$$

On zero denominators the branch has zero probability. Expanding
the detector amplitude and averaging $r$ cancels the terms linear
in just one sign. The surviving cross term is
$4sxy\operatorname{Im}(b_0\bar a_0)\operatorname{Im}(b_1\bar a_1)$
in the squared amplitude before the basis factor $1/4$.
Here 0 and 1 index the two receivers even if the meeting occurred
elsewhere. Hence the conditional mean product is $s q_0 q_1$.
If either tag is outside the mixed pair, all dependence on $s$
disappears. The code checks this difference on all 225 work and
phase combinations in each of the eight cases. Summing work uses
the unnormalized numerators and the full tag table.

### A prediction per opening with no prescribed meeting

Allow each incoming sign twelve questions at its successive holders
through the common strict comparison. Allow each outgoing single
eight questions to its first transfer as above. Require two
distinct destinations outside the meeting pair. Score every miss
zero. Correct the two outside $X$ answers' product by the sign of
$q_0 q_1 g_L g_R$. Use only the local coarse records and the
calibration, including work replies and the mixed-tag indicators.
Neither original sharp sign is read. The mean times $s$ is again
nonnegative on every coarse history.

The original immediate 6 and 5 comparison fits these deadlines.
Its positive contribution alone is at least
$9.4173\times10^{-6}$ **per opening**. Thus an unconditioned
experiment can see the distinction in principle. Conversely
the two quadrature numerators obey the same work-overlap bound
as the two later readouts. Applying the tick argument on the
incoming hands too gives a ceiling $\eta^4 a^4$ per opening,
since a hit needs two incoming and two outgoing ready answers.
No sample size or typical flight time is inferred from these
bounds. All the surviving information still passes through two
sharp records at one meeting.

## What the probes establish

**OW-08.** The [pair count and local continuity](ENCOUNTER.md)
track the disappearance of one positive and one negative deviation.
Here the surviving probes can additionally reveal a joint phase
in fresh records outside that comparison. The matched moves require
pre-existing probes. Their costs are paid from measured reserves.
There is no independent energy assignment to two or three radiative
products, or electric identification of the pair. The comparison
does not count photons.

**OW-29.** A response at two receivers can be produced entirely
by local readings and the reverse transport of singles during
matter exchanges. The [paired field evolution](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and [scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383)
require more. No transverse field pair, calibrated range or limiting
speed is inferred here. Changing an incoming link, carrying an
independent record outside the strict pair, or finding a distinct
signal before cancellation would change the hypotheses of the
two-tag explanation. With identical sharp tags, matched other
inputs and no such route, the unchanged rule predicts exactly
zero residual dependence.

To replay from the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.joint_phase
python -B -m model.candidate_laws.duet.openwave.joint_phase_sample
python -B -m model.candidate_laws.duet.openwave.meeting_phase
~~~

The second command reruns all 4,096 histories and can take several
minutes.
