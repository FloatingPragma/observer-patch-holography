# Which object carries the two readings?

[Experiment](README.md) · [Charged comparison](carrier.py) ·
[Angular pulses](ANGLES.md) · [Checks](test_current.py)

## An obstruction from the sharp charge reading

Restrict to the isolated doublet P. Suppose one
antiunitary reverses all circulations, preserving P.
Two independent odd responses on that pair suffice
to force the square of this operation to be −I.

Indeed represent one nonzero traceless odd response by
a real multiple of Z in its eigenbasis. The other has
a nonzero off-diagonal entry since the two responses
do not commute. Make it real by a change of phase.
Reversal must exchange the two eigenvectors of Z
up to phases, followed by conjugation. Reversing the
real off-diagonal entry fixes the relative phase to
−1. Applying the antiunitary twice gives −I. Every
Hermitian effect invariant under this reversal is
scalar on the pair, as direct multiplication shows.
The [two planar commands](ANGLES.md) give the required
noncommutation. The [law](LAW.md) also supplies such
an antiunitary explicitly on the effective columns.

Require a joint reading of a booking and the terminal
carrying charge to be even. In the placement-only model
one such effect is rank one before restriction. It
remains at most rank one on P. At a booking of positive
weight it is nonzero. To see the size, take the two
stationary columns related by Θ. Their local matrix
Fᵢ satisfies Fᵢ†Fᵢ = pᵢ I, with pᵢ the booking
probability on either input. Either sharp placement
row therefore gives eigenvalues 0 and pᵢ. At report
20721 the separation is .035965. With the wall it
is .018907 at 2412. No choice of reversing map can
keep those readings even and reverse both pulses.
This exclusion uses access to the sharp terminal
charges. Seeing only the sum would miss it.

## A charge-preserving alternative

Attach one binary label to the moving lower 5. Retain
both placements as a separate degree of freedom.
Supply the same memory sector, mean hold and electric
writes. Let the [combined currents](LAW.md) act on
the transported label and let H be their generator.
In the compensated coordinates use

    H' = I_arm ⊗ H + g (I_arm−S_arm) ⊗ I,     g = π/4.

The second term is the [compensated placement exchange](../assignment/SPIN.md).
It carries the label with 5 and has the neutral contact
rate. The [implementation](carrier.py) can build the
full matrix. The survey uses the exact even and odd
decomposition. The equal arm superposition has the
entire H spectrum and the other combination has the
same spectrum shifted by π/2. The extra detector row
is √g times the arm difference. It vanishes throughout
the measured equal branch, also in the applied fields.
The common label has no separate bare price.

Apply Θ within each arm and conjugate the arm coefficients.
This reverses every scalar field command, squares to
−I and preserves the joint position and charge effects.
For either sharp arm the projected effect is pᵢ I/2.
Conditional on a sharp booking and arm, both independent
inputs can thus be recovered. Any construction retaining
both nonzero sharp effects and making each scalar on
the pair needs rank at least two at each such outcome.
A binary label attains this bound for this local
factorization. The argument does not specify which
hardware registers realize it. The tag and its
transport are extra resources. There is no derivation
of this additional sector from the registered v4
single stocks.

## Could the marker carry the label instead?

Hold two independent mixed low pairs in the same home
preparation. Filter each with the odd response R to
the planar Y command. This requires no assignment
analyzer. If s is the measured amplitude of the
success block, amplify as in the [order test](ANGLES.md).
Choose 2047 repetitions with the inactive boundary or
127 with the wall, using the pilot amplitudes. Call
the resulting positive amplitude b. Interfere bI
on a reference with ±bR/s on the signal, retaining
both branches and every failed flag. The selected
block is b(I±R/s)/2. Either sign has probability
b²/2 on the mixed input. These additional filters
use calibrated scalar attenuation, coherent reversal
and ideal spectral selection.

Read the locations on separate copies. Require the
first arm to carry 5 on each and the ordered starts
to admit the [four-booking circuit](../assignment/README.md).
Keep the second, neutral terminals fixed. Turn off
ordinary propagation and arm exchange. Run the
two layers on the first terminals alone, including
the written electric currents, trivalent memories and
reversible field adjustment. This is a separate
gated command with the holding phases compensated.
The lower can leave its original marker during the
comparison. There is no claim of a freely bound pair.
The [exchange proof](../assignment/EXCHANGE.md) uses
only the occupied rail of the lowers. Neutral transfers
are unnecessary. On isolated matching edges the
combination of currents adds no spin rotation, since
only one real direction contributes at each endpoint.

For incoming eigenvectors u,v of the same or opposite
sign, the score on admitted i,j is

    |⟨Fᵢu,Fⱼv⟩|² / (2 pᵢ pⱼ).

The calculation includes every admitted start with its
actual weight pᵢ pⱼ/4. It independently evolves both
tagged inputs on the most probable circuit. The two
conditional scores sum to 1/2 by completeness. A tag
left on the inactive marker gives 1/2 in both cases,
because neither history transports it. A random
unpolarized spectator on 5 gives 1/4 in both cases.

| Missing directions | Filter per input | All flags and starts | Same sign | Opposite |
| --- | ---: | ---: | ---: | ---: |
| Inactive | .092609 | .00008529 | .495212 | .004788 |
| Charged | .150412 | .00039824 | .498882 | .001118 |

The last two columns condition on all flags and starts.
Multiply by the acceptance column for scores per two
prepared inputs. For acceptance a and conditional
score s the probability of a negative outcome per
two prepared inputs is a(1/2−s)/2. This follows
because half the accepted trials give score zero.
With opposite filters and the inactive boundary that
probability is .000021117. The marker-only transport
control gives zero. Across 2²⁰ independent trials on
the ideal model the probability of missing every
negative event is below 3 × 10⁻¹⁰. This is a power
calculation. A misclassification or false trigger
rate on that scale needs independent calibration.

The result distinguishes the two
specified locations of the label. An apparatus that
moves a separate label at every charged hop can
reproduce the same records. The test establishes
transport within the stated interventions. It does
not establish elementary particle identity.
