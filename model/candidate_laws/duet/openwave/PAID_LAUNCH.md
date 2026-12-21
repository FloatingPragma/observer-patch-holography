# Can a launch phase change the direction of a real payment?

**Yes.** Give home 0 one spare half-unit of reserve and release
the ordinary lottery. Both the mean number of questions and the mean
number of ready ticks before payment can agree between two launches.
Yet the first payment slightly favours 6 on one launch and 4 on the
other. The winning receiver's next ready answer predicts an even
larger signed difference. Counting its waits instead reverses the sign.

[Calculation](paid_launch.py) · [Receipt](paid_launch.json) · [Duet](../SPEC.md).
Run `python -B -m model.candidate_laws.duet.openwave.paid_launch`
from the repository root. These are predictions for repeated trials.

## 1 · What moves

Use the 20 homes of L0, all single loads, all edges blank. Give 0
reserve 3.5 and everyone else 3. The only movable reserve is one
half. Every load comparison preserves the loads. No face pays.
Whichever home holds the half can pay it along any of its three
contacts. The rule preserves the budget exactly. Changing the launch
does not change the work initially available.

Use the lower three levels at 0, 4 and 6. Prepare 4 and 6 in
$e_0$, the others outside these three in $e_4$. At 0 prepare a
direction in the equal-score plane $e_1,e_2$. The plane and its
[Pauli axes](QUIET_RANK.md) are supplied. Release the full lottery.
There is no route choice by the experimenter.

## 2a · Two clocks and a direction

Stop at the first payment. Observer 0 counts questions $N$, including
waits, and ready ticks $K$, including a tick when a partner waits.
Both counts include the paying event. Compare that event with its
recipient's copy. Let $F_k$ be its occurrence at neighbour $k$
and $p_k$ its probability. Score +1 for 6, −1 for 4 and zero for 1.
The expectation is $D=p_6-p_4$.

The two launch directions are antipodes. We picked their axis by
requiring both count means to agree, using only the count responses.
Take the normalized cross product of the two rows of plus-minus
differences in the X, Y, Z frame. It gives approximately
$(.908908715,.035489956,-.415482142)$.

| Launch | Mean questions | Mean ticks | To 1 | To 4 | To 6 | $10^6 D$ |
|---|---:|---:|---:|---:|---:|---:|
| Plus | 36.523629 | 30.967689 | .366510982 | .316743650 | .316745368 | 1.719 |
| Minus | 36.523629 | 30.967689 | .366510982 | .316745238 | .316743780 | −1.457 |

The difference in $D$ is $3.17589\times10^{-6}$. On the separate
axis $(2,-1,3)/\sqrt{14}$ the difference is $3.57163\times10^{-7}$.
The table is a floating-point solution. With one million independent
trials per arm the standard error on the first difference would be
about .00113, from the sum of $p_4+p_6-D^2$ in the two arms divided
by the trial count and square rooted.

[Three other averages on either clock](PAID_CLOCKS.md) determine
all three payment probabilities. Thus the two stopping distributions
differ even at equal means. The same study gives a count-based
simulation that gets the frequencies right and fails on a joint
observation at $N=1$.

### Summing over every proposal

In units of 1/600, a load edge weighs 13 split equally between
orientations, a face 12.5 and a directed reserve question 1.
The total weight touching 0 is 82.5. Write

$$
 g=e^{-3/16},\quad m=e^{-2/16},\quad
 d=e^{(\gamma-3)/16},\quad r=e^{-1/32}.
$$

These are the floor ready probabilities for scores zero, one and
$\gamma$, followed by the multiplicative change when holding the
half. Each draw before payment has probability at least $3rg^2/600$
of paying. Hence the clock counts have finite means.

Keep the joint operator on the three lower hands. Each upper
partner can be summed out because its readiness is scalar and
the turns preserve its two levels. On each participating hand
sum the two filters of the [specification](../SPEC.md), retaining
the ready phase. On a load with two ready answers replace that
branch by the two agreed port turns following the filters.
On a successful payment remove the branch and record its address.
Average over proposals. If $C$ is the resulting no-payment map,
the visits in units of 600 proposals are

$$
 V=[600(I-C)]^{-1}\rho.
$$

The inverse sums the convergent geometric series. It acts on
$9^3$ coordinates. Apply it to the equal mixture on the launch
plane and to each of the three Pauli differences with the two
ground receivers fixed. Any output row evaluated at Bloch vector
$v$ is column zero plus half the dot product of the remaining
columns with $v$. The two count rows on $V$ are $82.5$ times its
trace and $82.5$ times its trace against 0's ready effect, respectively.
The computation checks mass conservation and the linear residual.
The [interval calculation](PAID_CLOCKS.md) checks the payment rows
independently.

### A prediction for the receiver's next answer

Let $B_k$ be the joint probability of $F_k$ and a ready answer
on **the recipient's next question**. Openings with another
recipient score zero. To calculate it split $p_k=L_k+H_k$ for
$k=4,6$ by the two recipient scores in the payment filter. The
two entries in each receipt are those unnormalized weights.
Observers only need the payment and the next answer.

Before selection by the partner, every address has the same
opportunity weight $w=\mathbb E[K]/82.5$. Removing the partner
filter gives $p_1=dw$ and $L_k/g+H_k/m=w$. No intervening event
can change the paid hand or its price before its next question.
Consequently

$$
 B_k=r(gL_k+mH_k)=r[(g+m)p_k-gm w],\qquad
 B_6-B_4=1.658867901\,D
$$

with the coefficient rounded. Scoring waits gives
$[1-r(g+m)]D$. The sign flips. Resetting each recipient to one
common ready probability independent of its history would give a
gain between zero and one. The actual filter selects the paying
histories and retains the filtered hand. This explains the large
ratio without amplification of energy.

With both port turns disabled the recipient odds reduce to
$d:g:g$ for every launch. Direct branch checks at 4 and 6 use two
sharp levels and a superposition. Reversing the reserve arrow
leaves the payment blocked and removes the factor $r$ in the
second answer. With the real arrow, [7 and 15](PAID_RELAY.md)
can each receive the very same half on the relay's next ready tick.

## 2b · Can this signal behave as a free field?

Take the X pair $(e_1\pm e_2)/\sqrt2$ at 0. After discarding $n$
of 0's questions or $n$ of its ready ticks ask whether the **next
payment by 0** goes to 6. If the half is elsewhere, wait for its
return. Every opening counts. Keep the clock fixed. The
[interval check](paid_clocks.py) gives a plus-minus difference
$\delta_0>1.91\times10^{-6}$. The [late bound](PAID_DECAY.md)
applies to this same binary report. The difference is nonzero
somewhere in every 14,580 consecutive delays, even as it tends to zero.

Test the [one-cell Maxwell comparison](QUIET_WAVE.md) from
[One action and one motion](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and the [scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383).
Assume zero current, one common stable step per mark, and a fixed
affine or quadratic map from the fields at the cut to the **expected
whole report**. An instantaneous affine meter with a field-dependent
stopping time need not meet this last condition.

On a stride of $N$ marks the field prediction has at most $q$
unit-modulus frequencies. The [return inequality](QUIET_WAVE.md)
forces a maximum absolute error on the contrasts of at least
$[|\delta_0|-(2^q-1)b]/2^q$, where $b$ bounds the Duet contrast
at every positive stride. The [tests](../test_duet.py) check
both clocks.

| Readout | $q$ | Stride $N$ | Late bound $b$ | Error exceeds |
|---|---:|---:|---:|---:|
| Affine | 11 | 800,000 | $3.30\times10^{-25}$ | $9.3\times10^{-10}$ |
| Quadratic | 61 | 1,200,000 | $4.61\times10^{-38}$ | $8.28\times10^{-25}$ |

This excludes that closed-cell interpretation of the paid signal.
Different clock rates, an open region, a source or an evolving
detector can change the comparison. OW-29 still needs a transverse
response, dynamics on a calibrated clock and a speed. The
[incoming sign](PAID_INCOMING.md) tests which part of this effect
can be brought in by moving matter.
