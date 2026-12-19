# Can two readers get opposite entropy changes?

**Yes, even with finite labels.** Conditional on one delivered
encounter, the predicted entropy decreases with an eight-entry
register and increases with its 104-entry refinement. Both use
the same records and the same mathematical change of weights.
The entropy changes are small calculations under the ideal
instrument. They are far below what one observed pair could
estimate empirically.

[Setting test](HANDS.md) · [First plan](LABEL_PLAN.md) ·
[Interval calculation](interval.py) · [Tag](selector.py) ·
[Refinement plan](REFINE_PLAN.md) · [Enclosures](selector.json)

## 2a · Fix the actual comparison

On [L2-821093](sample/spindle/records/L2-821093), active
write 2, the first eligible edge is 4, between homes 0 and
64. The loads $(0,2)$ go to $(1,1)$. The measured magnitude
is $1.26090870585609$ to the displayed precision. The signs
are minus and plus. Receiver 0 seals at its own write 249
and receiver 319 at 247 after the 225 active writes.
Use the [same reference clocks](README.md#the-count-in-the-transactions).

Follow the delivered comparisons back through the incoming
exchanges, including the first link update. With the sign of
the contrast held positive, each plus probability has the form

$$
 p_j(x)=|c_j+a_j e^{ix}+b_j e^{-ix}|^2 .
$$

The [interval calculation](interval.json) gives plus chances
0.02711140713 and 0.67809092785 at this setting. They agree
with the native matrix rule. Conditional on the settings the
two draws are independent. Their four outcome probabilities
$q_y$ have harmonics through degree four. The sum of their
binary entropies $E(x)$ is the pair entropy. By the
[reset argument](HANDS.md#a-random-setting-already-in-the-journal)
all other signs, including later replies, have unchanged
conditional laws. Other past and future settings can be held
fixed in independent noise coordinates.

### Why a nonconstant response matters

The entropy of a finite list of nonnegative trigonometric
probabilities with a nonconstant member cannot itself be a
trigonometric polynomial. Drop identically zero terms and
choose a real arc on which all are positive. Write them as
Laurent polynomials in $z=e^{ix}$. A nonconstant member has
a zero away from zero, since a monomial real and positive on
the arc must be constant. Continue the logarithms once around
such a root, avoiding the other roots and zero. The entropy
changes by $-2\pi i\sum_y m_y q_y$ with nonnegative root
multiplicities $m_y$, at least one positive. This is nonzero
back on the arc. A Laurent polynomial would return unchanged.
The numerical witness below independently tests a particular
direction.

## A comparison that the unlabelled answers miss

Let $f$ be the half-normal density and $\delta=0.30$. Take
the coefficients $w_j$ of

$$
 (1-z)^3\prod_{k=1}^4(1-2\cos(k\delta)z+z^2)
$$

divided by their largest absolute value. Put $w_j$ on
the window of width 0.01 starting at $a+j\delta$ for
$j=0,\dots,11$. Call the result $g_a$. The triple root
at one cancels the integrals against $1,x,x^2$. The other
roots cancel harmonics 1 through 4. The cancellations hold
pointwise in the offset inside each window. The
[initial test](interval.json) encloses the entropy integral
and variation distance for two choices of $a$.

Now take $g=g_{0.08}-g_{0.18}$ and $\epsilon=0.001$.
For $|t|\le1$ the density $f+t\epsilon g$ is positive.
This preserves the moments above and all four unlabelled
answer probabilities. The binary label $C$ records
$1.25<x<1.40$. Just the two windows with $j=4$ are
inside this interval. Their opposite integrals preserve
the hit rate too. The actual magnitude is a hit outside
the windows. The widths, translates and hit interval are
designed choices, made with the setting known.

### A tag in the records

There is a way to define the two endpoint ensembles with
no new random draw. At the first opening put
$O=(lo+hi)/2$. The incoming electric signal is zero.
Use the [outward sums](../../unison_loom/balance.py)
$Z_i=(DO)_i/3$ at homes 0, 1 and 2. These rows have
disjoint edges, $DD^T=3I$ on them and $DC_{\rm loop}=0$.
Thus the $Z_i$ are independent standard normals independent
of the contrasts and angular loop projection. With $\Phi$
the normal CDF, set $U=(\sum_i\Phi(Z_i))\bmod 1$.
It is uniform even conditional on any two of the three.
Define $Q=+1$ if

$$
 U<\tfrac12(1+\epsilon g(x)/f(x))
$$

and $Q=-1$ otherwise. The recorded $U=0.6300199721$ gives
$Q=-1$. Under the ideal law the tag is balanced and the
density of $x$ conditional on either tag is $f\pm\epsilon g$.
Mix the tag classes with weights $(1\pm t)/2$. The original
law is $t=0$. This is postselection by a delivered comparison.
Its physical admission as a two-sided preparation at fixed
proper volume is open.

Only after dropping the tag and its auxiliary readings along
with $x$ are we claiming invariance of the unlabelled pair and
other unaffected readings. The joint distribution of all three
auxiliaries can change. Keeping any two individually or jointly
leaves their law unchanged even given $x$. For the entire
continuous register in the original independent noise coordinates,
differentiate the density tilted by $1+tQ$. In $-\mathbb E[Q\log p]$
the three separate Gaussian costs each cancel. The magnitude
cost cancels by the second moment, all unchanged conditional
costs cancel and only $\epsilon\int g E$ remains. Deterministic
copies and seals add no independent entropy. A differential
entropy here uses fixed meter units. File lengths and floating
point output counts have a different meaning.

## 2b · Two finite readers of the same comparison

Each reader keeps both signs. Marginalize the tag and the
auxiliaries. In the fine reader label the 24 windows separately
and keep two residual categories according to $C$. This refines
the binary label. For a category $B$ and answer $y$ the base
mass and derivative are $b=\int_B f q_y$ and
$d=\epsilon\int_B g q_y$. Then $S'(0)=-\sum d\log b$.
Both residuals have zero derivative. The code integrates
each harmonic by the complex error function and checks
the marginal sums. The [tests](test_records.py) integrate
the four direct probabilities separately.

| Register | Derivative in nats | Entropy at plus minus entropy at minus |
|---|---:|---:|
| Signs only | 0 | 0 |
| Binary label and signs, 8 entries | −1.98764648 × 10⁻⁸ | −3.97529296 × 10⁻⁸ |
| Windows and signs, 104 entries | +2.73858040 × 10⁻⁹ | +5.47647460 × 10⁻⁹ |
| 16 parts per window, 1,544 entries | +2.73737196 × 10⁻⁹ | +5.47405738 × 10⁻⁹ |

The derivatives have absolute interval radii below
$5\times10^{-21}$. The windows subdivided into 2, 4 and
8 parts also give positive derivatives. The curvature bound
$\sum d^2/(b-|d|)$ certifies the negative sign over the
entire binary path and positivity for $|t|\le 1/250$ on
the fine paths. We make no claim of global monotonicity on
the latter. If the tag is also kept, the derivative at zero
is half the endpoint difference by the chain rule. The
continuous calculation gives $(2.737\pm0.00049)10^{-9}$
using a midpoint sum with bounded second derivatives.
All enclosures treat the delivered floats as the supplied
inputs and ideal mathematical rotations as the response.

**Consequence for the geometry.** The two finite registers
cannot each be the whole inside entropy for the same area
and price on this variation. The [shared area bound](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L269)
gives at least $1.13075\times10^{-8}$ nats per unit $t$
of stationarity error on one register. The missing slope
is exactly that of the extra label conditional on the coarse
record. If one saturated stock covers both, the coarse
openness must increase relative to the fine openness by
that term, as in [the refinement identity](Stock.lean).
This explains why picking a convenient label cannot by
itself establish a gravity theorem. One needs a physical
rule for the record boundary and an independent geometric
comparison.
