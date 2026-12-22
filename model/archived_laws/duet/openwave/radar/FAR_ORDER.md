# An ordered return at the opposite listener

**After a meeting on 3–4, a payment out via 11 and back via 13 can
be more likely at 12 than the reverse.** The signed difference changes
with the ready phase. It is far below the current instrument's
resolution. The [ordinary return test](FAR_PORTS.md) can locate a slow
response even under a scalar rate model. This comparison tests something
extra.

[Interval calculation](far_order.py) · [One-half preparation](REVERSAL.md)
· [Settled frequencies](SETTLED_WORDS.md)

## 2a · Which histories?

Use the [controlled positive opening](MATCHED_ORDER.md) and undo
setting. Take the portion with **only 3 slow** among 2, 3, 4. It has
positive probability on the interchanged preparation. The other two
hands each have positive probability of remaining upper, independently
of the incoming hand from 0 on this setting. A second comparison uses
only 4 slow. Both patterns can be identified from the limiting
same-name returns on 12's list. The predictions condition on the
actual pattern. A finite preliminary classification would add its
own error, large compared with the signed effect.

Use the launches from reserve 5 at 12. Let $P_{ij}$ be the frequency
of a receipt from $j$ before any further outgoing reserve offer,
**among all launches via $i$**. Score zero on every censored trial.
Do not renormalize by the number of completed returns. Use the
ordinary lottery at every step.

| Port pair $i,j$ | $P_{ij}-P_{ji}$, T at 3 | T at 4 |
|---|---:|---:|
| 11, 13 | $4.94966\,10^{-16}$ | $-4.94966\,10^{-16}$ |
| 11, 17 | $3.70995\,10^{-15}$ | $4.18870\,10^{-15}$ |
| 13, 17 | $4.18870\,10^{-15}$ | $3.70995\,10^{-15}$ |

The independent-rate control has a symmetric transient matrix for
the mobile half. Each interior crossing and its reverse have equal
weight. Killing at an outgoing offer adds a diagonal term. The
three return weights at 12 are the same. The Green matrix and
hence the return matrix are symmetric. More generally, reversal
of the recorded paths forces symmetry for reversible stationary
models with these equal launch frequencies and the same stopping
rule. A process with directional memory could still fit.

## 1 · What the ready phase changes

Within a fixed settled pattern put $B=\bigotimes_h e^{-G_h/16}$
restricted to its sectors. This stationary weight is the same at
every placement. Write $D_h=e^{-iG_h/16}$. Apart from global phase
the ready filter is $D_h |M_h|$. The control changes every $D_h$
to its inverse or removes this phase. It preserves the immediate
readiness probabilities.

For a branch $K$ from one placement to another, reverse it with
$\sqrt B K^\dagger B^{-1/2}$. The trace of a stationary path equals
that of the reversed path with these branches, by cancellation of
the square roots and cyclicity of trace. The reversed branches
are exactly the opposite-phase branches up to one common conjugation
by $V=\bigotimes_h D_h^\dagger$ and scalar phases.

* Diagonal filters commute with $B$ and $V$. Reverse a successful
  payment by switching its donor at the new prices. The sum of prices
  is unchanged. Keep the direction of a failed or empty offer.
* On a jointly approved quiet comparison write $K=U D |M|$ on
  the two participants. Here $|M|\sqrt B$ on that pair is scalar.
  The reversed operator is $D^\dagger U^\dagger |M|$, the conjugate
  by $D^\dagger$ of $U^\dagger D^\dagger |M|$. The inverse turn uses
  the other equally likely setting. Erase this setting in the test.
* Stable face questions perform only diagonal measurements.

The launch and receipt exchange roles. A successful interior transfer
avoids 12. Failed inward offers retain their direction. Thus reversing
a successful window gives another successful window with swapped names.
Stationary launch frequencies agree on the three ports. Consequently
reversing the phase transposes $P$, and removing it forces exact
symmetry. This argument concerns the reserve reading. A clock that
also retains every hidden turn setting would need a different comparison.

## 2b · How the numbers were obtained

At a stationary full launch, the remote T at $b$ has normalized
weight proportional to $e^{-G_b/16}$. The launch acts only on D
homes. Track a 3 by 3 unnormalized operator at $b$ for each of
19 possible away holders, hence 171 coordinates. Sum the native
ready and wait branches at all 165 proposal slots touching $b$.
On approved loads replace the ready output by its equally weighted
two turns. Redirect successful transfers to the new holder. Absorb
returns and stop on the six outgoing slots of 12.

[The checker](far_order.py) solves this linear system at 192-bit
interval precision in geometric coordinates. Each reported signed
contrast in the program has rounding error below $5\,10^{-28}$.
It separately recalculates the reflected placement and both phase
controls. For empirical frequencies, truncate each window at $m$
further reserve questions of 12. Its unresolved fraction is at most
$2^{-m}$ in the limit because each such question chooses 12 as donor
with probability one half. Apply the [finite-word result](SETTLED_WORDS.md)
and then increase $m$. The stationary average need not describe the
first launch on a particular history.

This supplies a distant phase-sensitive probability on the same
continuations that can carry both units of work. It gives no free
Maxwell propagation, independent angular axis or conversion from
question counts to travel time.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.far_order
~~~
