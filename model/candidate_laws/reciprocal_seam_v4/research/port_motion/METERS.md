# Which readings fix the price?

## Work and clock

On accepted trials each receiver holds the bridges closed
and activates the near comparison. For input with both
angular components on the [selected plane](ORDER.md), the
home to tip overlap is reduced by the factor c. Let p and t
be the old [odd sign and tip probabilities](../pair_guide/READINGS.md)
measured before the change of apparatus. The prediction is

    W = g(1−c+2cp)+9zt,     upper fraction = (W−m)/(h−m).

Independently choose one of five perfect matchings of the
bipartite contacts uniformly, using the same port phases.
Such a decomposition exists since the neighbours of any
subset have at least its size by degree counting. Remove
one matching at a time. The measured mean negative sign
is (1−c)/2+cp. The [meter](meters.py) evaluates the summed
probability on all 24 near seats and samples this comparison
and the tip on separate copies. Their costs are 2g times
the negative rate and 9z times the tip rate.

For the clock compare the held contact against parking with
the [integer-delay bank](../pair_guide/READINGS.md). Retain
both energy components. With 144 binary delays the high
frequency multiplier has magnitude |cos(h/2)|¹⁴⁴ < 10⁻¹⁸.
The low component survives. Read both quadratures at all
nine offsets with the same delay mixture. The [reader](../open_guide/return_clock.py)
requires resolved contrast and unique winding in the declared
low window. The clock uncertainty assumes matched,
stable exposure and phase, including the reference.

## An independent reading using only motion

On additional emitted copies measure the near seat as home,
tip or their equal sum using one setting per preparation.
Keep the indicated outcome. The [replay](replay.py) includes
the three success probabilities. The spectators are unchanged.
Open both bridges for one matched count. At B recombine
the prepared angular mode at home and tip. Randomly read one
of those seats and subtract the corresponding blank. Double
this difference. For each orbital input x the result estimates
x† T x. On an eigenvalue r of M the response is

    f(r) = (k sin(E)/E)²/2,    E = √(k²+r²).

Only half the near input is opposed. Only this part reaches B
by the [block calculation](BANK.md). The three readings a,b,d
give a real symmetric T with diagonal a,b and off-diagonal
d−(a+b)/2. Each rate has error ε, so each diagonal has error
4ε and each off-diagonal has error 8ε. Allow 12ε on the
larger eigenvalue by the maximum absolute row sum.
The function f decreases for 0 ≤ r ≤ 2 since E < π and
sin E − E cos E increases there from zero. The measured
neutral gain and the tip range give h ≤ 2g+9z < 2.
Consequently the larger reading gives m. Invert at both
endpoints, including twice the uncertainty in k by the
one-count unitary bound. Reject an interval crossing either
limit. No fitted arrival, delay price or charged work enters
this inversion. Its interpretation assumes the signed bridges
and the opposite B block.

## What should the other receivers see?

The [forecast](predict.py) uses the old meters, the neutral
gain and the colour calibration. If g,z have half-widths u,v,
allow R = 2u+9v on each line by operator variation. Allow
(2g+9z)ε₀+2R+10⁻⁸ on W with the original rate radius ε₀.
For that work error D allow (D+R)/(h−m−2R) on the upper
fraction. This follows by varying the two endpoints of a
convex combination. For either line r at count T the far
probability from a near input is

    |exp(−irT)−cos(ET)+i(r/E)sin(ET)|² / 4.

Weight the two answers by the measured mixture. Orthogonal
orbital components add when home and tip are pooled. Add
2T(R+2u)+10⁻⁷ to the fraction error by unitary variation.
The port share at j is (1+n₀·nⱼ)/12 from the angular
projector. The replay propagates the actual blank and
emitted one-body matrices through all 72 seats. On fresh
copies each far receiver samples either its home or its
tip with equal probability. Double the difference of the
two rates. Allow 4ε on this excess and 48ε on the sum.

At count 140 a [colour probe](exterior.py) independently
reads the charge. Recombine the prepared angular mode onto
one far port at both seats. The entire excess lies there.
Freeze the supplies. Use the [six colour comparisons](../balanced_tip/PROBE.md)
across the last feed oriented outwards. For local total N
the reading is −3N on the left and +3N on the right. The
restored intermediate home label drops out since only the
endpoints move. Thus the empty intermediate calculation
applies also on a conjugate home with the assumed reversible
endpoint permutation. The colour reader receives sign counts
and its separate zero and unit calibrations.

For the far home and tip let B be the restricted one-body
matrix of the blank and D the increment. The spectator
background is a Slater product, as the original two
occupied columns evolve independently of emission and
all further stock operations during flight are quadratic.
Conditioning on a pure added column gives double probability
det(B+D) by the occupied minors. Each such D has rank at
most one. For a mixture **subtract det(D) from det(B+D)**
using the averaged D. This gives the affine extension in
the [scalar check](Reading.lean). Using the determinant
of the full average alone overcounts doubles by more than
.06 at the highest setting. The [independent check](test_release.py)
uses all 25 columns and three roots of unity. The trace
gives the mean, fixing the single and empty probabilities.

The two-source comparison swaps two near blocks, each
with one stock. A graded swap gives one occupied crossing.
The unobserved partners remain in place. If the measured
two-seat purity is U, the plus rate for input ports i,j is
(1−U(1+nᵢ·nⱼ)/2)/2. The [forecast](../pair_guide/orientation.py)
uses three sign banks on one output. The replay contracts
both swapped alternatives including both partners. Angular
alignment alone does not force the plus rate to vanish.

## Error accounting

Use 2³⁰ simulated draws per reported conditional bank. The
[fixed radius](meters.py) ε = √(log(2·8192/.01)/(2·2³⁰))+10⁻⁸
covers fewer than 8,192 new binary marginals including
multinomial bins and order success totals. Allocate another
10⁻⁷ numerical margin to each delay rate. For the colour
slope use the [weighted bound](../balanced_tip/PROBE.md)
with seven differences at family risk .01. Propagate both
endpoints through both divisions. The near selection and
source emission probabilities are computed directly.
The separately reused gain, colour, source work and purity
calibrations carry their [own radii](../pair_guide/READINGS.md).
Add the applicable family risks for a joint claim. None
of these bounds covers a change of apparatus or clock.
