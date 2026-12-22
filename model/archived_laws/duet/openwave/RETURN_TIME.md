# Can the sender hear the beat in the return times alone?

**The phase of the travelling hand affects when observer 0 sees it
return.** A double takes 15.21337 ticks on average. A vacancy
takes 15.21817. Reversing the phase advance exchanges these predictions.
At the other end, observer 6 gives exactly the same timing distribution
for both signs. The two clocks mark the same departure and refund.

These are finite probabilities of [Duet](../SPEC.md), a candidate
under investigation. The final repair law remains open.
[Calculation](return_time.py) · [Receipt](return_time.json).
The [four launch settings](TIME_READER.md) use this timing law to
predict a different receiver's work reading.
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.return_time
~~~

## 2a · When does the load move?

Use the far [first return](FIRST_RETURN.md) on L0. Give 0 and 13
opposite deviations from single occupancy. Begin with blank edges.
Give 0 and 6 reserve 3.5 each and all others 3. Start the hand at 0
in the ground ray of the triplet T. All others have the upper doublet
ray $e_4$. Repeat with $e_4$ also at 0 as the D control.

Select the first question touching either 0 or 6 if it moves the sign
from 0 to 6 and gives phase answer 4 on the new single at 0. Sum all
work answers. The chance of this launch is .03762558 for T and
.04431447 for D. After launch keep every history, including all holds
and waits. Stop at the first reverse crossing. Let $N_i$ count ready
answers of home $i$ after launch through that crossing. The detector
uses only these counts and the two transfers. No later hand reading
enters the timing test.

| Moving hand | Mean at 0 | Returned by tick 10 of 0 | By tick 20 of 0 | Mean at 6 |
|---|---:|---:|---:|---:|
| T, double | 15.21337 | .49225973 | .74238906 | 12.99896 |
| T, vacancy | 15.21817 | .49226456 | .74240856 | 12.99896 |
| D, either | 12.99896 | .55089297 | .79830288 | 12.99896 |

The launch turns a sharp triplet into a mixture of amplitudes at
two scores. On later ready answers the relative phase advances.
An accepted hold can turn that phase difference into a change of
readiness at 6. That changes when 0 gets the joint answer needed
for motion. On 6's own clock the answer at 6 is already ready at
each tick. Only the return setting and readiness of 0 remain to
be tested. Both have constant probabilities there.

Three controls change the traveller after launch while preserving
the first-tick return probability .06558835 at 0. Erasing the
initial coherence gives mean counts 15.16072 and 15.17239.
Removing the phase from the ready amplitude gives 15.22118 for
both. Conjugating that amplitude exchanges the two timing laws at
every age. These are calculated changes of input or
instrument. D uses the unchanged law.

**A fixed waiting rate per launch fails.** Put
$S(n)=P(N_0>n)$. Even if each launch draws its own constant survival
factor $q$, the prediction $S(n)=E[q^n]$ requires
$S(20)\ge S(10)^2$ by nonnegative variance. The two T values of
$S(20)$ fall short of this lower bound by .00018924 and
.00020384. D gives equality. Even the control with the phase
removed violates the bound. This test detects a changing response.
The separate phase controls test its origin.

## 1 · Account for both clocks

The [launch check](cycle.py) exhausts all 180 subsequent settings.
Both spare halves have been spent. Only the reverse crossing can
change the ledger. While away, the hand of 0 remains in D at price
3, with ready probability $d=\exp[(\gamma-3)/16]$. At 6 only a
successful hold on 0–6 can turn the carried hand before the return.
The triplet stays in the plane spanned by the ground ray and the
score-one component of its launch. The checker compares its hold
and return maps with the [native pair instrument](../quantum/instrument.py)
on that whole plane, summing all return detector answers.

The two launch turns are inverses. On the active plane the two
off-diagonal entries of a unitary have equal magnitudes. Rephasing
the second basis vector makes the entries equal. In this basis the
inverse is the complex conjugate. The hold reverses the launch
turn. Thus switching signs and conjugating the ready amplitude
conjugates the entire traveller history, starting from the same
ground input. Wait amplitudes are real. All timing probabilities
survive conjugation. Deleting the ready phase makes the two signs
indistinguishable by these counts.

Sum out proposals missing both homes. They cannot affect these
observations. Of those remaining, a fraction $u=.34$ touch 0
alone, the same fraction touch 6 alone and $b=.32$ touch both.
Each load setting on 0–6 accounts for $v=.052$ of all remaining
proposals.

Let $R,W$ be the unnormalized ready and wait maps at 6, $H$ the
turn on a hold, $I$ the identity map and $\rho$ the launch density
at 6. Count ticks with variables $x$ at 0 and $y$ at 6. Write
$a=1-d+dx$ and $B=W+yR$. The map for continuing without a return is

$$
T(x,y)=u(aI+B)+baB+vdxy(H-2I)R .
$$

The last term replaces two ready-ready branches. One becomes a
hold with its turn. The other terminates. Each proposal under
this restriction has return probability at least $vd e^{-3/16}$,
so summing the continuing histories gives

$$
E[x^{N_0}y^{N_6}]
=vdxy\,\mathrm{tr}\!\left[R(I-T(x,y))^{-1}\rho\right].
$$

To read either marginal set the other variable to one and write
the resulting map as $T_0+zT_1$. Summing misses gives the continuation
to one tick $A=T_1(I-T_0)^{-1}$ and the return functional
$f=vd\,\mathrm{tr}\circ R(I-T_0)^{-1}$. Return at tick $n$ has
probability $p_n=fA^{n-1}\rho$. At 6, $f$ equals the trace times
$vd/(u+b)=.07692926$. Thus the full law there is geometric.

## 2a · Recover a frequency using only the timing probabilities

At 0 the four modes in $p_n$ include a damped conjugate pair.
For the double its angle is .056964 radians per tick and modulus
.923764. For the vacancy these are .069000 and .922028.
The receipt gives both real terms and the sine and cosine
coefficients multiplying the damped oscillation at age $n-1$.

Use only $p_1,p_2,p_{11},p_{12},\ldots,p_{61},p_{62}$.
For $i,j=0,\ldots,3$ form $L_{ij}=p_{1+10(i+j)}$ and
$M_{ij}=p_{2+10(i+j)}$. These factor into rows $fA^{10i}$ and
columns $A^{10j}\rho$, with one extra $A$ between them for $M$.
Since $L$ is invertible, $J=L^{-1}M$ is similar to $A$.
The prediction $(LJ^{74})_{00}$ for the withheld tick 75 is
.0004165069 for the double and .0004186097 for the vacancy.
This is an internal prediction from the four-dimensional response.
The checker compares every age through 101 against direct iteration
to $10^{-12}$ and the recovered roots to $10^{-7}$.

The matrices have condition numbers between one and ten million.
The reconstruction needs precise probabilities. Even a million
independent launches would give a standard error near .000020
for the tick-75 fraction, about ten times the sign difference.
These calculations use no sampled trajectories.

## 2b · What can the clocks agree on?

Both homes identify the same transfers and compare counts between
them. Their unshared ticks need no common order. For T the probability
that both counts equal one is .04526347. The probability that 0
counts one while 6 counts more is .02032488. D also allows this
ordering of counts. Equating the two raw counts with exact home
and carried proper times in common units would violate the flat
return bound in [T5](../../../candidate_laws/REQUIREMENTS.md) on these histories.
No independent range or conversion to proper time has been established.

**OW-02, OW-03 and OW-30.** A phase-sensitive delay in motion
follows from readiness and the hold turn. The measured return
refunds exactly the outward work for either block. [P4](../../../candidate_laws/REQUIREMENTS.md)
still needs kinetic work after the field share, independent momenta
and a held dispersion prediction on the same body. The
[rest-frequency theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean)
assumes a mass and frame. These clocks supply neither, and their
different readings leave a local waiting process viable.

The [reunion test](REUNION.md) also checks arbitrary positive
local rates against two recorded trips in opposite directions.
