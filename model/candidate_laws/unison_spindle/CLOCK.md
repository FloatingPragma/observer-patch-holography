# Which clock turns can an observer count?

**The active records bound two angles. They leave the number of
turns uncertain.** Home 0 on L2-6093 can reproduce this comparison
from the packets it received. Its partner 319 can do the same.
Each has 1,729 signs through write 52. The closest faster choice
at fixed fractional rate loses by 20.29 natural log units. At
an adjusted rate the same 55 extra turns fit better than the
ordinary clock. A separate exchange of the last signs changes
that comparison.

[Rule and bookings](README.md) · [Reader](clock.py) · [Likelihoods](clock.json)
· [Variable rates](profile.py) · [Tests](test_spindle.py)

## 2a · The prediction given to the detector

The reset is $(e_0+e_3)/\sqrt2$. The plus projector tests the
same ray on even homes and $(e_0+i e_3)/\sqrt2$ on odd homes.
A read resets the hand on either outcome. Reconstruct the ordered
contacts and transfers from the load tuples. Use only opening
contrasts to generate the port pulses. The [link reader](../unison_loom/reader.py)
propagates their effect with the observed transfers. A swap
triggers a read at both ends that write. The signs do not drive
the settings or the future read mask.

At each write the part along the marked axis remains unchanged,
the perpendicular triplet gets a factor $z=\exp(-ix)$ and the
doublet gets $w=\exp(-iy)$. Apply all ordered pulses and transports
before projecting. The active prediction after a hand has aged
a writes has the form

$$
P(+\mid\text{comparisons})=\left|\sum_{j=0}^{a} c_j z^j+b w^a\right|^2 .
$$

The reader advances the coefficients. The [direct check](flight.py)
propagates each hand at the chosen phases with spectral link updates.
The largest difference at the nominal calibration through the test
window is below $4.8\times10^{-10}$. This is a numerical check.
The window limits sensitivity to accumulated numerical error.
Every sphere runs to its own seal. The checks omit the later active
signs from the fit.

The likelihood conditions on the transaction and instrument
settings. Each sign can be withheld from the predictors. A packet
can bring its setting and its outcome together, so this is a
conditional test. A prediction of the local seal before opening
its sign is possible separately.

### Two angles without assuming their ratio

Searching the two angles independently on a 48 by 48 grid and
refining four starting points gives the following estimates in
radians per write. The grid search supplies estimates only.

| Source of settings | Low | High |
|---|---:|---:|
| Nominal apparatus | 0.52360 | 1.37080 |
| L1 signs combined | 0.58663 | 1.42095 |
| L2 signs combined | 0.52763 | 1.37197 |
| L2-6093 alone | 0.57650 | 1.41310 |

Freezing the L1 estimates gives log likelihood −3,170.51 on
7,425 L2 signs, compared with −3,158.08 for the nominal
apparatus and −3,924.55 for Loom's original free turn.
The L1 fit improves on that control by about 754 log units.
These cross-sphere summaries are external checks.

## Can one binary instrument supply the theorem's two fringes?

On write one, each amplitude has three coefficients, $a+bz+cw$.
Its probability is a constant plus a linear combination of cosines
and sines at $x,y,y-x$. The six columns are the real and imaginary
parts of $2(\bar a b,\bar a c,\bar b c)$. Use the first six
triggered destinations by address, with no sign selection.
On L2-6093 these are 0, 1, 2, 3, 5 and 13.

The [interval calculation](rank.py) starts from the exact recorded
binary opening values. It follows transfers backwards and evaluates
the first-write port formulas at 192-bit precision. On each of the
eight spheres the six by six determinant has absolute value above
$9\times10^{-7}$ in the ideal real formula.
[Enclosures by address](rank.json)

Assume one elapsed-time distribution for the six trials conditional
on these settings. Rephase the columns about the proposed time.
This is an invertible change of each pair. If **the exact six
probabilities** equal the nominal ones, the two mean compensated
cosine deficits vanish. For the supplied irrational frequency
ratio, [the two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
then fixes that common elapsed time almost surely.
[Spindle implication](Fringes.lean) · [Spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1643)

Lean checks the rephasing identity and the implication from the
injective response and equality. The detector formulas and interval
certificate supply the response and its rank separately. Each
archived detector returned one sign. The exact equality and a
common time law across settings remain hypotheses. Finite
precision also permits arbitrarily close returns at high winding.

## 2b · What remains at finite precision?

Set $\rho=(3+\sqrt5)/2$. Compare the nominal readings with a
constant low angle $x+2\pi n$, $0\le x<2\pi$, and a high angle
$\rho(x+2\pi n)$ modulo $2\pi$. Use the same rate on each
write in a history. The fixed test takes $x=\pi/6$, with 0 on
L2-6093 as primary receiver. It uses the measured signs without
phase compensation. The variable-rate calculations and comparison
of terminal signs are exploratory.

For each fixed candidate use the likelihood of the ordinary
apparatus divided by that candidate's likelihood. Under the
candidate, the expectation is at most one. Exclude it at 20.
This gives a 95% confidence set under the conditional independent
sign model, covering the true rate if in the tested family.
It supplies no posterior probability or guarantee across different
post hoc analyses. The full angle search even allows independent
angles before intersecting the surviving region with the stated
frequency ratio. A sufficiently flexible classical sign model
can reproduce these probabilities.

### Checking a continuum of rates

For a square with half-width r every phase displacement along a
radius has generator norm at most r per write. The first and
second derivatives of an age-a amplitude along the displacement
are bounded by $ar$ and $(ar)^2$. Taylor's formula bounds the
probability remainder by $2(ar)^2$. For the one-parameter line
of slope $\rho$ centre each generator by subtracting a scalar.
The norm bound becomes $\rho r/2$, giving remainder
$(a\rho r)^2/2$. With observed probability q at the centre,
add the remainder and $10^{-7}$ numerical allowance to form B.
The tangent inequality for log gives the upper bound

$$
\sum\log B+r\sum_j\left|\sum (\partial_j q)/B\right| .
$$

Subdivide every square whose upper bound survives. Intersect
the retained squares with each winding line. Keep the full
envelope for later tests, including holes. The upper bounds
are analytical and evaluated in floating point. The allowance
exceeds the observed implementation discrepancy. It is no
uniform machine error proof. [Primary bounds](profile.json)
· [Other spheres](repeat.json)

## Predict each owner's last sign

Every transfer forces a reset. From the owner's last reset until
the seal, only that home's own pulses and clock turns enter.
Opening serves as reset for a home that never read. Before the
last check every owner has all active packets. The first empty
check is one step after the last arrival. Withhold the seal sign,
form the prediction, then verify each owner's final commitment.
[Reader](seal.py) · [1,600 forecasts](seal.json) · [Checks](test_seal.py)

Each row gives home, reset write, seal write, running probability
of plus, stopped probability of plus and observed plus indicator.
The running clock has lower mean squared probability error on
every sphere. In 27 cases a final active reset on an even home
is followed by a minus at the seal. The ideal stopped control
gives those readings probability zero. No inference requires
27 copies of one experiment to be available to one owner.

### An additional exchange of the seals

The [follow-up](meeting.py) starts from the sealed archives.
Each home offers its address, neighbours, end label, final sign
and local hash. The ordinary [reference flood](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/delivery.py)
carries them. Each receiver recomputes each sender's chain
from its active root, the agreed active digest, the arrival
lists and the sign. The comparison assumes honest origins and
lossless references. Hashes alone cannot prevent a dishonest
origin from issuing a replacement. Altering one sign while
retaining the commitment fails verification. Both receivers
recover the same ordered digest and forecasts. This adds
communication. It changes no past reading or time.

| History | Active only | Cumulative after exchange | Separate tests after exchange |
|---|---|---|---|
| L2-6093 | 0, 21, 42, 55, 76 | 0 | 0, 34 |
| L2-7093 | 0, 21, 34, 55 | 0 | 0, 55 |
| L2-8093 | 0, 34, 55, 68 | 0, 55 | 0, 55 |
| L2-9093 | 0, 21, 34, 55, 76 | 0, 55 | 0, 55 |

The cumulative rule checks the same likelihood ratio after
active signs and after multiplying by the conditional likelihood
ratio of the seals. Each sign counts once. Under any fixed
alternative this product is a nonnegative supermartingale.
Stopping on the first crossing of 20 bounds the chance of a
false exclusion at the two looks by 1/20. For each surviving
active interval, subdivide into 256 pieces and bound the joint
likelihood on every piece. The separate rule tests active and
terminal signs separately at 40 each. Its error bound uses
the union bound. Both rules are reported because the ordering
of the evidence matters.

The lower log advantages against winding 55 in the cumulative
test are 3.206 and 3.016 on the first two histories, the latter
just above $\log 20=2.996$. On L2-8093 a low angle of
0.549216 plus 55 turns survives both looks. On L2-9093
0.551030 plus 55 turns fits the combined data better than
nominal. These witnesses keep the ratio fixed. No comparison
identifies arbitrary variable rates, independently moving
clocks or windings above 78.

[Receipts and bounds](meeting.json) · Separate active intervals
for [6093](intervals-L2-6093.json), [7093](intervals-L2-7093.json),
[8093](intervals-L2-8093.json) and [9093](intervals-L2-9093.json)
