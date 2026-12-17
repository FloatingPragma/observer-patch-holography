# A late field reading at A remembers the early split

**2a · Same negative launch.** Start with the [guarded v5 fork](fork_audit.md).
Keep E's 5 and any classical mixture $(a,b,c,d)$ of the four neutral
placements. Use the same isolated appointments EA, AB, then BD and AC
together. A (1600534730) counts three contacts per sweep. Ignore any number
of complete, uninterrupted sweeps, then wait a further independent random
number of sweeps, at most **3,460**. At that boundary A reads which
of its three electric links are nonzero. Every trial counts.
[Interval checks and full release replay](test_fork_current.py)

With $u=(1,P(EA),P(AB),P(AC))$ from these bits, the rows below act
on $u$ to recover $x=b+d$ and forecast the **unseen** nonzero frequency
at BD on matched copies with the same wait rule. BD need not know A's
elapsed sweep count. Both sides must identify the same release boundary
within the sweep.

| Reading | Constant | EA | AB | AC | Error gain |
|---|---:|---:|---:|---:|---:|
| $x$ | −26.95526886 | 40.74082069 | 4.64491976 | −17.12015538 | 63 |
| $P(BD)$ | .87599925 | −3.46673886 | 2.77383810 | 4.46295102 | 11 |

The last column multiplies the worst absolute frequency error. Allow
another $2\cdot10^{-8}$ for printed coefficients. The calibration is
the inverse of A's four rows on the four launch columns, determinant
above .000004. The fourth field plays no part in the inversion.
After an extra unread home-charge question at E on its **first** visit,
the same rule infers $x>1.67$ and underpredicts BD by more than .082
on every placement. This control keeps the actual primary split fixed.

## Why the wait removes age

On the [20 word and link alternatives](fork_bounds.py) the sweep is
unitary. Its 20 phases are distinct, separated by chord above .001395.
For each of the 190 pairs take the ratio $t$ of its unit multipliers,
choose $n$ so $c=\mathrm{Re}(t^n)<0$, and put $w=1/(2(1-c))$.
Independently draw $0,n,2n$ with probabilities $w,1-2w,w$ and add
the draws. The test uses the first $n$ reaching a principal phase separation
of $\pi/2$ or more, verifying strict negativity in each case.
Then $w+(1-2w)t^n+wt^{2n}=0$. Every off-diagonal phase disappears
from the averaged effect. It commutes with the sweep and equals the
infinite Cesàro mean. This holds for every added whole-sweep delay
independent of the draws, including a different delay for each input.

The [v5 law](../../SPEC.md#release-and-detection) supplies the spectrum
for this calibrated wait. No phase measurement is needed on the unknown
launch. The test encloses the spectral calculation with complex balls
and replays the ordinary fields after another 37 sweeps. Rounding each
$w$ to 40 binary places costs at most $190/2^{40}$ in total variation,
hence under $1.1\cdot10^{-8}$ extra in $x$.

## What fails for the action

On entry to an active contact use $I-S$ for exchange in units of
$g=\pi/4$, with $S$ the link-carrying swap. Its expectation is twice
the odd rate with a supplied joint sign detector. The ordinary unequal
report agrees on the first pass. **On the second it can reverse the
contrast.** AC gives $A-C>0.066$ in exchange but below $-0.249$ in
unequal frequency.

For the second sweep all four exchange contrasts $A-C$ exceed .066.
At all three layer entries every electric power contrast is either
zero (untouched since the first visit) or positive (EA and then AB).
The [previously calibrated two-arm score](fork_diameter.md) now gives
$A-C=0.504230$ instead of zero. Thus even allowing separate nonnegative
coefficients for all the electric waits cannot restore that reading
with any positive exchange contribution.

Averaging also fails. Change the uniform weights along $(3,4,-3,-4)$.
D's entire primary law $(a+c,b,d)$ stays fixed. Under the same random
wait, the [test](test_fork_current.py) gives **strictly positive**
derivatives on every one of these records:

* above .82 for each active exchange in units of $g$,
* above .024 for each active unequal probability,
* above .0019 for each link's nonzero probability at any layer entry.
  Each such bit is exactly $E_j^2/9$ on this release.

No nonzero nonnegative sum of these averages, even with a constant
offset, has the required $\log(2)\,dx$ at the reference. A signed
local inference does. Its mean is conserved at sweep boundaries.
The detector does not establish a conserved positive stress, an
energy flux or the proper geometric response required for OW-26.
