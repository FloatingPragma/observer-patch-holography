# Can the original contact measure the price of changing the routing?

**Yes for the mean switch work.** At zero battery drop the
two receivers infer a lower line between .15754 and .15779
from the switch alone with the original contact calibrations.
This test uses no twelve-port energy reading as an input.
At the highest setting the same inversion is much less precise.

| Battery drop | Left replica loss | Left signed work | Right signed work |
| ---: | ---: | ---: | ---: |
| 0 | .116052 to .116195 | .116239 to .116429 | .116245 to .116436 |
| 18 | .114475 to .114618 | .115113 to .115303 | .115113 to .115303 |
| 162 | .001419 to .001562 | .002132 to .002323 | .002116 to .002306 |

The intervals for loss and signed work are disjoint on each
of the six preparations. The switch changes the energy of
a mixture. Its work is generally different from the change
of the lower eigenvalue.

## Which hypotheses transfer?

Use the [signed switch receiver](https://github.com/FloatingPragma/observer-patch-holography/blob/4365ca7a891d6a65da19800378c5420f5d22a039/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/switch_receiver.md)
on replicas of the occupied near comparison. The receiver
law is a supplied instrument. This application changes the
inputs, supports and price degeneracy. No Level 202 data
enter the replay.

The old contact has one direct exchange on each bearing.
Choose one of the five [matchings](METERS.md) at random
on each new trial. All its pulses use full gain. On the
24 near seats the old matrix and each separate matching
are unitarily equivalent by a tip permutation with phases.
Their prices a₀,a₁ each have multiplicity twelve with
gap D = √(4g²+81z²). Only the old contact needs calibration.
Their average over the five new settings is the desired
angular generator. The average of their **mean changes**
therefore measures the desired work. Individual spectra
and finite evolutions need not agree with the average
generator. The [test](test_switch.py) rejects applying
the identical-spectrum calibration directly to the average.

Write P₀,P₁ for the two old projectors and Q₀,Q₁ for the
two new ones. The material x may include its untouched
partner. The first replica is the equal positive sum of
the two old prices. The other replicas occupy opposite
new prices. The total old high count k is 0,1 or 2.
Before resolving the final material price j, the three
amplitudes are

    P₀x/√2,   (P₀+P₁)x/√2,   P₁x/√2.

Apply Qⱼ to each. The two old replica outputs have k high
answers and the last replica has the complementary new
price. Total energy matches on each branch. The operation
on admitted inputs is isometric since the two old price
spaces at shared k are orthogonal after summing Qⱼ.
The endpoints have the same total spectra, so the map
can be completed within each total price. Hold all
degeneracies coherent. An additional copy of the input
price would destroy the middle sum.

The receiver loss is D(1/2+j−k). Instead score

    T = 2D (1[k=1,j=1] − 1[k=2]).

Its mean is D times the change of high probability,
exactly the expectation of the new minus old generator
on the unmetered input. Reversing the relative reference
sign replaces the middle sum by a difference and breaks
this test. The [simulation](switch.py) retains all six
outcomes. For 2³⁴ independent trials bound the two means
on each preparation using their ranges 3D and 4D times
√(log(24/.01)/(2·2³⁴)), with 10⁻⁸ numerical allowance.
Propagate both calibration endpoints for D.

## Predict the line from this receiver

On the isolated angular channel the effective transfer
coefficient c is real and common to both seats. The signed
work is g(1−c)(1−2p), with p the measured odd rate on
the original contact. The [forecast](predict.py) uses the
geometric c to predict the work. In the reverse direction
divide the signed work interval by the old gain times the
old sign interval. Subtract the result from one. The
[price](BANK.md) increases with g and z and decreases with
c on [0,1], so its extremal values follow by substitution.
The direct sign remains positive on these preparations.
At a vanishing sign the inference would be unresolved.
A complex effective transfer with unknown phase would
require another quadrature.

This comparison measures one replacement on fresh copies.
A cyclic instrument with a reset bill, an absolute price of
preparing the added charge and an implementation by scheduled
carrier visits are separate questions.
