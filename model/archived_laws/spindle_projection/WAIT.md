# Can a clock run between readings?

**Question 2a.** On all three arms, the signs reject both no
turn and a hand that turns only at its next read. The initialized
ray after the first positive can be unknown. This is a result
about the free turn of a supplied instrument. Its physical
interpretation remains open.

[Plan](WAIT_PLAN.md) · [Reader](wait.py) · [Counts and intervals](wait.json)

## The unobserved part of the wait

Use the [same complete panel](README.md) at homes 0 and 319.
Follow every hand that travelled and gave a positive on report
one. Its first subsequent sign ends the wait. An exchange at
any earlier report would trigger a read. Thus the intermediate
contacts act on the known home. The ending sign may be elsewhere.
Use the known contact operations, including the measured opening
contrasts and reconstructed links. The sign is withheld.

| Instrument | Immediate control | Wait 2 | Wait 3 | Wait 4 | Wait 5 | No next sign by the cutoff |
|---|---:|---:|---:|---:|---:|---:|
| Spindle Projection | 7,215 | 1,882 | 891 | 583 | 438 | 3,149 |
| Unison Spindle | 7,215 | 1,882 | 891 | 583 | 438 | 3,149 |
| Unison Loom | 8,035 | 2,030 | 970 | 630 | 457 | 3,325 |

Only waits of two to five turns enter the main comparison.
The cut is the earlier of report six and the end of active
repair. Count each first hand at most once. The comparison
conditions on the intervening ordinary history. It was planned
after looking at the earlier signs.

## Why an unknown output is possible here

The positive effect $P=|v\rangle\langle v|$ has rank one.
For any completely positive operation with that effect, each
Kraus operator vanishes on the kernel of $P$. It therefore
has the form $|w_j\rangle\langle v|$. The conditional output
is the same density $\sum_j|w_j\rangle\langle w_j|$ on all
inputs with nonzero success probability. Allow one arbitrary
such density per first detector parity across preparations.
The detector must use the same operation within that class
and act on the hand alone. The negative effect has rank four
and does not give this simplification.

Let $F_i$ be the reported contact product on the path at
report $i+1$ and $T$ a trial turn. After $k$ reports the
operator on the initial hand is

$$
F_k T F_{k-1} T \cdots F_1 T .
$$

Absorb the rightmost turn into the unknown output density.
For $k=1$ all steps now give the same possible predictions.
For larger $k$ the remaining turns are between different
measured contacts. To test a single closing turn, keep just
the leftmost $T$. A wait of two cannot distinguish that
alternative by itself. The test pools the different waits.

## Inverting the measurements

For each trial step pull the final effect back through the
remaining product. In each parity class take the residual
of the declared forecast at 1/3 against the Hermitian
coordinates of these effects. This choice of weights $w$
uses no later signs. For trial effects $E_i$ bound the
weighted mean above by the sum of the largest eigenvalues
of $\sum_i w_i E_i$ in each class. This holds regardless of
the accuracy of the projection or the forecast used for
power. Use the same two-sided allowance as in the
[fixed output comparison](METHOD.md#which-replacements-are-excluded).

At a cell midpoint bound the change of a single conjugation
per unit step by half the spectral spread $D$ of the generator.
Indeed the commutator with a projection has norm equal to
the norm of the off-diagonal block of the generator, bounded
by its distance to the middle scalar. A telescoping sum gives
$(k-1)D/2$ after absorbing the first turn. For cell width
$\delta$ add $\sum_i |w_i|(k_i-1)D\delta/4$ to cover the
entire cell. Keep all unexcluded cells out of 1,024 on
$[0,\sqrt{1/2}]$. At any true step, exclusion of the containing
cell costs at most 0.001 under the conditional draw model.

| Instrument | Positive signs | No turn, count / allowance | Closing turn only, count / allowance | Retained step |
|---|---:|---:|---:|---:|
| Spindle Projection | 859 | 58.14 / 15.49 | 55.74 / 15.16 | 0.2575 to 0.4040 |
| Unison Spindle | 844 | 63.58 / 15.67 | 61.78 / 15.41 | 0.2651 to 0.4047 |
| Unison Loom | 1,015 | 30.78 / 10.67 | 30.78 / 10.67 | 0.2258 to 0.4496 |

The upper bounds for the displayed alternatives have absolute
value below $10^{-10}$. Counts in the two comparison columns
are weighted. The closing turn uses the declared angle. For
Loom the doublet rotation commutes with the contacts, so moving
one fixed turn into the output is invisible. This explains
its identical scores.

**What is identified?** The three ranges overlap the field
reading. The weights vanish at the declared step by design,
so inclusion of 1/3 gives no independent evidence for that
exact value. Exclusion away from it carries the information.
Unrestricted detector changes, different waiting dynamics
and faster aliases outside the window remain possible.
This test cannot tell whether the hand measures proper
time or implements a phase once per local operation.
