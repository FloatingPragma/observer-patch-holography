# Can a charge carry its clock through the next measurement?

**The charge can continue after the detector has reset its hand.**
On 2,457 consecutive pairs of charge readings the second signs
challenge an instrument that preserves the last sign through an
immediate repeat. This works separately for vacancies and doubles.
The result concerns the hand in Spindle. A stable particle could
survive a measurement that disturbed its internal clock.

There is also an identification result for exact probability laws.
On the settings of just 24 writes, any fixed five-level instrument
of the form below giving the same conditional sign law must
reprepare the same hand after either sign. This includes a change
to the attempted measurement itself. The recorded sample has one
sign per trial and cannot establish equality of probability laws.

[Reader](hand_memory.py) · [Interval certificate](memory_rank.py)
· [Checks](test_hand_memory.py) · [Finite algebra](Returns.lean)
· [A return to the same home](REUNION.md)

## 1 · What survives?

Use the four 320-home [Spindle deliveries](manifest.json),
L2-6093, L2-7093, L2-8093 and L2-9093. The LF manifest SHA-256 is
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Receivers 0 and 319 compare both commitments on each settlement.
Follow the [ordered exchanges](CHARGED_FLIGHT.md) and check the
origin, destination, initial mark, final mark and preceding read.
A vacancy or double follows its hand on odd swaps. A strict loss
leaves two singles. A single never acquires the charge by being
swapped with it. Keep successive sign readings on legs that both
carry and retain the same mark. A leg can cross several contacts
in its last write. Count each second response once.

Use the actual [pulse and link reconstruction](OVERLAP_CLOCK.md)
and calibrated ordinary turn. Let $U_i$ be the full five-column
transport from a preparation or preceding detector to read $i$.
The two sign effects at parity $b$ are the projection onto
$v_b=(e_0+i^b e_3)/\sqrt2$ and its complement. The declared
instrument reprepares $v_0$ after either sign. The sign does not
select the contacts, transfers, detector settings or next read mask.
The tests condition on those settings. No delayed sign or seed
is used to obtain $U_i$.

## 2a · What the recorded signs distinguish

Suppose an immediate repeat always gives the same answer.
Keep the calibrated effects and transport. After plus the
post-measurement ray must be $v_b$. After minus the hand may be
in **any** state on the orthogonal four-dimensional subspace.
Allow a different operation on every trial. Require that other
systems cannot replace or kick the hand before the next test
except through the specified transport.

Let $E=U_j^\dagger |v_c\rangle\langle v_c|U_j$ for the next
read $j$ at parity $c$. Write $p=\langle v_0|E|v_0\rangle$
and $q=\langle v_b|E|v_b\rangle$. Under repeatability the next
plus probability is $q$ after plus and at most $1-q$ after
minus. The latter is the only possible nonzero eigenvalue
after compression to the minus subspace.

Set $u=q$ after plus and $u=\min(p,1-q)$ after minus. Bet
$p/u$ on the next plus and $(1-p)/(1-u)$ on minus. At true
conditional plus probability $r$ the expected factor is
$1+(r-u)(p-u)/(u(1-u))\le1$ under the comparison. Multiply
in order of the second readings, allowing a sign to establish
the next constraint. Independence of overlapping pairs is
unnecessary. The joint sign law factors in this order under
the declared instrument. For a memory-bearing alternative the
stated bounds must hold conditional on the earlier readings.

| Carrier | Pairs | Odd plus starts | Log score after odd plus | After minus | Total |
|---|---:|---:|---:|---:|---:|
| Vacancy | 1,216 | 128 | 25.86 | 43.56 | 69.43 |
| Double | 1,241 | 129 | 25.30 | 28.28 | 53.58 |
| Together | 2,457 | 257 | 51.16 | 71.85 | 123.01 |

Through write 52 or the earlier stop the 363 even plus starts
contribute exactly zero. Their repeatable output already equals
the reset. This is a control for the orientation of the detector.
A log score above $\log 60$ challenges a fixed repeatable
comparison with a nominal 0.05 allocation over the three rows.
The comparisons were developed on a known archive.

### How much of the previous plus ray can remain?

On odd plus starts let $P=|v_1\rangle\langle v_1|$ and
$D=1-\operatorname{tr}(P\sigma)$, where $\sigma$ is the
conditional next input pulled back through $U_j$. This loss
includes any additional disturbance in transit. To bound the
average loss, allow $u$ anywhere strictly between zero and one,
chosen before the next sign. Put $g=(p-u)/(u(1-u))$. For price
$m>0$ the expected bet is at most $\exp(c+mD)$, where

$$
c=\lambda_{\max}(gE+mP)-m-gu .
$$

Indeed $1+g(r-u)\le\exp(g(r-u))$ and
$r=\operatorname{tr}(E\sigma)$. The larger eigenvalue on the
two rays is
$(g+m+\sqrt{(g-m)^2+4gmq})/2$.
The reader chooses $u$ by balancing the slope $g$ against
$m$ times the derivative of
$(\sqrt{u(1-q)}-\sqrt{q(1-u)})^2$. The eigenvalue bound holds
regardless of that numerical optimization.

For each price multiply the bets divided by $\exp(c+mD)$.
The result has expectation at most one. Subtract the summed
$c$ and $\log(20\cdot3\cdot8)$ from the summed log bets and
divide by $m$ times the number of selected trials. Take the
largest lower bound over $m=2^{-2},\ldots,2^5$.
This covers the random number of selected trials with a
nominal simultaneous error of 0.05 across prices and rows.
Mean loss is at least 0.0246 on vacancies, 0.0214 on doubles
and 0.0395 together. The declared reset gives 0.5 on each.
These bounds leave many partial disturbances possible.

## 2b · What if every conditional probability agreed?

Fix the initial ray, block-preserving path operations and
trigger record. At each retained charge read allow an arbitrary
two-outcome completely positive instrument on the five-level
hand. Require its sum to preserve trace. Use one fixed instrument
per mark and parity across the L2 bookings. Allow the four
instruments to differ. There is no auxiliary memory between
reads or shared entanglement between initial hands. Equality
here means equality of the joint sign distributions at each
of these settings, including branches other than the observed
one. The two receivers can check the following implication.

### Identify the effect

Every propagated initial ray has equal squared norm in the
triplet and doublet. Its projector belongs to the real
24-dimensional space perpendicular in trace pairing to
$D_0=\operatorname{diag}(1,1,1,-1,-1)$.
Before the carrier's first measurement its incoming ray is
known. The first-read projectors span this space in each group.
So a competing plus effect differs from the declared one by
$aD_0$. Positivity on a triplet direction orthogonal to $e_0$
requires $a\ge0$. A doublet direction orthogonal to $e_3$
requires $a\le0$. Both effects are fixed.

### Identify the plus output

Every Kraus operator of an outcome vanishes on the kernel of its
effect, by summing squared norms. The plus effect has rank one,
so its normalized output is fixed even if the input varied.
The next plus tests $E$ span the same 24 directions. The output
difference must be a multiple of $D_0$. Its trace is zero while
$\operatorname{tr}D_0=1$, fixing the output to the reset ray.

### Identify the entire minus branch

For consecutive reads $i,j$, consider the history in which all
earlier signs on this charge were plus. The incoming ray
$x=U_i v_0$ is now known. These histories have positive
probability on the selected paths. Let $w$ be the projection
of $x$ onto the four-dimensional minus space at $i$.
The joint probability of minus then plus, conditional on that
history, is

$$
\operatorname{tr}(E\,\mathcal M_-(ww^\dagger)).
$$

Here $\mathcal M_-$ is the competing branch restricted to the
minus space. The product rows $ww^\dagger\otimes E$ span all
$16\cdot24$ directions. Therefore on every Hermitian input the
output difference from the declared branch is a multiple of
$D_0$. The minus effect fixes its trace and removes that
multiple. Complex linearity fixes the whole map, including
its extension beside an untouched reference.

This fixes the **composite** sign and output operation.
It cannot distinguish a sharp projection followed by a reset
from another implementation of the same operation. In this
class the outgoing hand contains no information about the
incoming ray once the sign has been written. The sign and the
charge track remain available to observers. Nothing here
excludes other memory, a different transport, another carrier
or a physical clock that the detector never addressed.

### Rank certificate

Use the first 24 writes and no outcome selection. Each cell
in the last three columns gives the number of rows and rank.

| Mark | Parity | First effect | Plus output | Minus map |
|---|---|---:|---:|---:|
| Vacancy | Even | 55 / 24 | 408 / 24 | 408 / 384 |
| Vacancy | Odd | 67 / 24 | 434 / 24 | 434 / 384 |
| Double | Even | 61 / 24 | 413 / 24 | 413 / 384 |
| Double | Odd | 59 / 24 | 411 / 24 | 411 / 384 |

The reader uses real diagonal and off-diagonal coordinates,
dropping one redundant diagonal on the five-level side.
The plus rows include the positive probability of the first
plus. The minus rows use the unnormalized projected inputs.
Rebuild all entries with outward-rounded arithmetic from the
exact binary opening reports. Verify strict positivity of
both branches on the required prefixes. Widen each entry to
a radius of $10^{-14}$ around a checked binary centre.
For a numerical left inverse $L$ verify
$\|LA-I\|_\infty<10^{-6}$ by interval row sums, so $A$
has full column rank. This certifies the ideal conditional
calculation on these inputs. The measured scores use floating
point and a separate spectral replay of all five columns.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.hand_memory"
python -B -m "$p.memory_rank"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_hand_memory.py
~~~
