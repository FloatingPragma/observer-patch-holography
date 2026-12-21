# Can a single sharp sign start the predicted beat?

**Yes, on this family of matched releases.** A native holding
contact starts the beat. Observer 9 sees its effect at cancellation
after six moves and one last meeting. With both signs the advance
is **0.0625 radians per ready tick of 11**. The separate price
reading at 19 predicts this number even on an upper-only
preparation with no beat. The signal survives pooling all three
first holds and summing over ready and wait outcomes.

[Run the calculation](sharp.py) · [Payment and two clocks](POLARITY.md)
· [Confined clock](../CYCLE.md) · [Earlier free turns](../SELF_START.md)

## 2a · Launch without a relative phase

Use the [L0 preparation](POLARITY.md) with one positive lap at
14, three positive laps at 4, and sign $t$ at 11 with its opposite
at 9. Initialize 11 on $e_0$ before its first question. All other
hands are upper. On the free lottery match an approved load
question that holds the sign at 11. Keep **every** possible
partner. The weights below are proportional to the probability
of both approvals, each setting having 13 lottery entries.

| Partner | Weight given this start | Initial signal for + | Initial signal for − |
| ---: | ---: | ---: | ---: |
| 10 | .347364 | −.004541 | .005765 |
| 12 | .326318 | 0 | 0 |
| 16 | .326318 | −.005525 | .003465 |

Use one fixed union of homes for all address words, namely the
route, these partners and face 2. Take the first proposal touching
this union for the hold. Its chance including approvals is .00683739
per prepared opening. On that same union match the next addresses
to $k$ stable face-2 questions addressed to 7 and then
11→16→6→0→1→5→19→9.
The last setting is the one that would move the sign into a single.
Directions and number of questions are selected from the records.
There is no drive between holds and release. Questions outside the
union cannot alter these hands, prices or edges. The face is blank.
Its other four actors stay upper. Sum all their answers.

For this **address word** count the joint probability $J_k$ of
$k$ ready replies at 11, approval of all seven contacts and tag
0 or 3 at 9. Include every work answer and all outcomes at the
other homes. The work meter at 9 is diagonal in the score groups.
On the incoming triplet the two tags together read ground weight.
They can be summed over that meter. Score zero if the route fails.
$T_k$ uses the same rule without the terminal tag restriction.
$J_{k,W}$ inserts one more face question with 11 waiting after
the $k$ ready answers. The hold distribution is fixed across all
words. No other successful answers appear in the denominator.

## 1 · Remove populations by leaving one extra reply unreported

At the same reserve, first replies on sharp levels give
$p=.4873610767$ and $q=.5187931657$. Put $a=\sqrt{pq}$ and
$b=\sqrt{(1-p)(1-q)}$. Define

$$
Z_k=\frac{J_{k+1}+J_{k,W}-J_k}{T_0 a^k}.
$$

After the first hold only two scores occur. The two ready
amplitudes have relative phase advance of magnitude $\delta$.
Every wait amplitude is real. The ready and wait filters act
diagonally on the two score components. Summing the extra reply
multiplies either population by one. Its difference from omission
therefore retains only the cross term. That term acquires
$a e^{i\delta}$ per ready and $b$ per wait, up to conjugation.
A fixed subsequent probability is linear in the unnormalized
two-component density matrix. Consequently

$$
Z_k=\Re(Ce^{ik\delta}),\qquad
Z_{k+2}=2\cos\delta\,Z_{k+1}-Z_k .
$$

This applies to any fixed continuation independent of the earlier
answer count, including sums over later branches with failures
retained. Each partner can have a different $C$. Averaging with
the same weights preserves the recurrence. The proof requires the
quiet interval at 11 and a linear joint score. A ratio conditioned
on later success can change the frequency estimate.

## 2a · Test a rate measured without the oscillation

On independent copies take the **upper-only** ordinary and strict
next-ready probabilities at 19. Their log ratio gives
$\delta=.0625$ under the [Duet conversion](POLARITY.md).
Use only $Z_0,Z_1$ for the unknown phase origin and amplitude.
The measured probabilities of the longer words agree with the
recurrence to $10^{-11}$ in normalized signal. Conversely, using
only $Z_0,Z_1,Z_2$ recovers the same acute angle within
$2\,10^{-10}$. These tolerances refer to numerical evaluation.

| Ready ticks after hold | + signal | − signal |
| ---: | ---: | ---: |
| 0 | −.00334844 | .00312719 |
| 1 | −.00345327 | .00299675 |
| 2 | −.00354461 | .00285460 |
| 3 | −.00362211 | .00270131 |
| 25 | −.00181071 | −.00196469 |
| 50 | .00331840 | −.00315979 |
| 75 | .00186577 | .00191226 |
| 100 | −.00328744 | .00319152 |

An axial first hold with 12 preserves the sharp ground ray.
Removing coherence after either oblique hold also gives $Z_k=0$
because both diagonal contributions cancel. Continuing the first
two pooled values with the zero-angle recurrence misses the signal
by over .010 at 100 on either sign.

The probabilities $T_0$ are .00003215 and .00001232. At 100
they are $6.34\,10^{-35}$ and $2.28\,10^{-35}$. Even these
figures condition on the address word and first hold. A finite
sample at those ages is far beyond the evidence here.

## 2b · Change the clock and keep every intermediate reply

Let $B_k$ sum the same successful route and terminal tags over
**all** answers to $k$ face questions. Now count questions at 11.
The slope $(B_{k+1}-B_k)/T_0$ has the form $\Re(Cm^k)$ with

$$
m=b+a e^{i\delta},\qquad |m|=.9990178893,\quad
\arg m=.0314425730.
$$

The program sums native branches with their multiplicities through
three questions and checks this recurrence. For example, for the
positive probe $B_0=.00002529357$ and $B_3=.00002496581$.
The same finite implication predicts normalized slopes +.00303937
and −.00282971 at question 100 for the two signs. The longer
pooled predictions use the formula. No long sample was taken.

**Limit for OW-03.** The sign starts sharp and the response survives
transport. The number of ready ticks and the number of questions
yield different phases. Other admitted histories insert extra
turns, and a stationary hand can also exhibit the
[score beat](../CYCLE.md). The payment has yet to be identified
with inertial rest energy in an independently calibrated geometry.
This comparison establishes neither an unrestricted material
clock nor a mass shell for OW-30.
